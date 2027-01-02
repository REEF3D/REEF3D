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

#include"pic_f.h"
#include"cfd_device.h"
#include"cfd_device_kernels.h"
#include"cfd_share.h"
#include"levelset_solid_extend.h"
#include"cell_index.h"
#include"field.h"
#include"lexer.h"
#include"fdm.h"
#include<algorithm>
#include<atomic>
#include<climits>
#include<cmath>
#include<cstdint>
#include<cstdlib>
#include<cstring>
#include<iostream>
#include<mutex>
#include<type_traits>

// N 60 on one rank: the loops over the particles by the kernels of a device (cfk_pmove to cfk_ppair, cfd_device_kernels.h).
//
// The particles live in the memory of the device, which the host shares, sorted by cells: the cell, the place in it (0 to 1, which
// keeps the digits of single precision), velocity and gradients, and its number in the lists of the host with the id and the volume
// in double. Kernels (the sort too: dev_regroup) and the loops of the host (relaxation zones, reseeding) work on them there. pic_f::P is a copy for
// everything else (output, checkpoint, redistribution, solids that move): dev_pull writes it where it is read, dev_host where
// it is changed; then the next loop on the device takes the particles from P again (dev_build). A particle a kernel cannot
// do (next to a solid, in the air away from the water, out of the grid) is marked and done by the function of the host.
//
// The particles in the ghost cells of an inflow (B 60) or of the waves and an outflow at the boundary (B 98 3, 4, B 99 3, 4, 5) stay
// with the host (pic_dev::out): 3 layers of cells. What they give to the cells next to the boundary is added there (dev_beside).
//
// Not with: 2D, F 81 2, FLIP, floating bodies, porous layers, periodic sides, mesh refinement.
// These run in the threads of the host. REEF3D_CFD_DEVICE_PIC=0: all of it. REEF3D_CFD_DEVICE_PIC_CHECK=1: the host does every
// loop too, and the largest differences are printed.

struct pic_dev
{
    cfd_device *dev = nullptr;
    bool failed = false, checked = false, usable = false;
    long cap = 0, nf = 0, nc = 0;
    long oX[2]={0,0}, oC[2]={0,0}, oV[2]={0,0}, oS[2]={0,0}, oO[2]={0,0};    // two sets of the particles, cur is the one in use, the sort writes the other
    int cur = 0, curv = 0;                          // curv: that of the velocities, which the sort leaves where they are
    long oD=0, oR=0, oU[3]={0,0,0}, oW[3]={0,0,0}, oPHI=0, oOUT=0, oN[3]={0,0,0}, oP[3]={0,0,0};
    long oE=0, oT=0, oM=0, oL=0, oQ=0;              // dev_regroup: the new ones by columns, those of a column, how many leave it, which; oQ: list of cells
    long bNEAR=0, bGO=0;

    bool devok = false;             // the particles on the device are right
    bool hostok = true;             // those of pic_f::P are. Both can be, one always is
    bool moved = false;             // the displacements of the step are there (dev_g2p)
    bool near = false;              // the cells next to solids are marked
    long np = 0, nv = 0;            // the particles, the places of velocities in use
    std::vector<double> id, vol, drop;  // id, volume and drop (pic_air) by the number of a particle, which it keeps
    std::vector<int> spare;             // numbers no longer used
    int used = 0;                       // the numbers from here on have not been
    std::vector<pic_data> out;      // those in the ghost cells of an inflow or of the waves at the boundary: with the host, never on the device
    std::vector<long> col;          // the first particle of a column
    std::vector<int> cells, top;    // the cells of a list; dev_top
    std::vector<double> vc;         // the water of the particles per cell (dev_water)
    std::vector<int> in, at, list, num;     // dev_sort: column and k of a particle; the particles by columns; those of each part

    // REEF3D_CFD_DEVICE_TIME=1
    double tk[CFK_N]={};
    double tbuild=0.0, tsend=0.0, tkern=0.0, tread=0.0;
    long nbuild=0, nhost=0;

    lexer *plex = nullptr;

    long first(int c, int k, int nz)
    {
        if(dev->precision()==2)
        return col[c]+long(static_cast<double*>(dev->numbers())[oO[cur]+long(c)*(nz+1)+k]);
        return col[c]+long(static_cast<float*>(dev->numbers())[oO[cur]+long(c)*(nz+1)+k]);
    }
};

namespace
{
bool pic_check()
{
    static const bool v = [](){const char *e=getenv("REEF3D_CFD_DEVICE_PIC_CHECK"); return e!=nullptr && e[0]=='1';}();
    return v;
}

// eight particles the kernel has taken
bool none8(const unsigned char *g)
{
    uint64_t w;
    std::memcpy(&w,g,8);
    return ((w+0x7676767676767676ull)&0x8080808080808080ull)==0;    // all below 10
}

// the place of the velocity of a particle with the numbers C
template<class REAL> long dev_vat(const REAL *C)
{
    return long(C[4])*4096 + long(C[5]);
}

double tick(double &sum, double t)
{
    const double n = cfd_device_clock::now();
    sum += n-t;
    return n;
}

void say(const char *what, double d, double v)
{
    std::cout<<"PIC check "<<what<<": device - host "<<d<<" of "<<v<<std::endl;
}
}

void pic_f::dev_free()
{
    if(pd!=nullptr)
    delete pd->dev;
    delete pd;
    pd = nullptr;
}

// the particles there are
size_t pic_f::number() const
{
    return pd!=nullptr && !pd->hostok ? size_t(pd->np)+pd->out.size() : P.size();
}

bool pic_f::dev_check() const
{
    return pic_check();
}

bool pic_f::dev_use(lexer *p)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_PIC"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || p->N60<=0 || p->M10!=1 || amr || patch || porous || number()==0)
    return false;

    if(pd==nullptr)
    pd = new pic_dev;

    if(!pd->checked)
    {
        pd->checked = true;
        pd->plex = p;
        pd->usable = p->j_dir==1 && p->N40==5 && single && apic && p->F77==1 && p->X10==0 && !pic_dem_bodies(p)
                     && !per[0] && !per[1] && !per[2] && p->knox>=8 && p->knoy>=8 && p->knoz>=8;
    }

    return pd->usable && !pd->failed;
}

// the arrays, for the particles there are and a fifth more
bool pic_f::dev_open(lexer *p)
{
    const long np = long(number());

    if(pd->dev!=nullptr && np<=pd->cap)
    return true;

    if(pd->dev==nullptr)
    {
        std::string err;
        pd->dev = cfd_device::create(p->N60,err);

        if(pd->dev==nullptr)
        {
        std::cout<<"N 60 "<<p->N60<<": "<<err<<" - the particles run on the CPU"<<std::endl;
        pd->failed = true;
        return false;
        }

        std::cout<<"N 60 "<<p->N60<<": the loops over the particles on the device: "<<pd->dev->name()<<std::endl;
    }

    pd->cap = np + np/5 + 1024;
    pd->nf = long(p->imax)*p->jmax*p->kmax;
    pd->nc = long(p->knox)*p->knoy*p->knoz;
    const long ncol = long(p->knox)*p->knoy;
    const long len[3] = {p->knox+2L*marge+1, p->knoy+2L*marge+1, p->knoz+2L*marge+1};

    long o = 0;
    auto take = [&](long n) { const long at = o; o += n; return at; };

    for(int q=0; q<2; ++q)
    {
    pd->oX[q] = take(4*pd->cap);
    pd->oC[q] = take(6*pd->cap);
    pd->oV[q] = take(12*pd->cap);
    pd->oS[q] = take(2*ncol);
    pd->oO[q] = take(ncol*(p->knoz+1));
    }
    pd->cur = pd->curv = 0;
    pd->oD = take(4*pd->cap);
    pd->oE = take(ncol+1);
    pd->oT = take(ncol);
    pd->oM = take(ncol);
    pd->oL = take(pd->cap);
    pd->oQ = take(2*pd->nc);
    pd->oR = take(pd->nc);
    for(int c=0; c<3; ++c)
    pd->oU[c] = take(pd->nf);
    for(int c=0; c<3; ++c)
    pd->oW[c] = take(pd->nf);
    pd->oPHI = take(pd->nf);
    pd->oOUT = take(4*pd->nf);
    for(int d=0; d<3; ++d)
    {
    pd->oN[d] = take(len[d]);
    pd->oP[d] = take(len[d]);
    }

    if(o>=long(INT_MAX))
    {
    std::cout<<"N 60 "<<p->N60<<": too many particles for the device, they run on the CPU"<<std::endl;
    pd->failed = true;
    return false;
    }

    pd->bNEAR = 0;
    pd->bGO = pd->nc;
    pd->dev->build(o,pd->nc+pd->cap);
    pd->devok = pd->moved = pd->near = false;

    if(pd->dev->numbers()==nullptr)
    {
    std::cout<<"N 60 "<<p->N60<<": no memory for the particles on the device, they run on the CPU"<<std::endl;
    pd->failed = true;
    return false;
    }

    // widths of the cells, distances of the centres, by the number of the cell + marge
    const double *N[3] = {p->XN,p->YN,p->ZN}, *C[3] = {p->XP,p->YP,p->ZP};
    for(int d=0; d<3; ++d)
    {
        std::vector<double> w(len[d],1.0), s(len[d],1.0);

        for(long m=0; m<len[d]-1; ++m)
        w[m] = N[d][m+1]-N[d][m];
        for(long m=0; m<len[d]-2; ++m)
        s[m] = C[d][m+1]-C[d][m];

        pd->dev->put(pd->oN[d],w.data(),len[d]);
        pd->dev->put(pd->oP[d],s.data(),len[d]);
    }

    // the kernel radius squared
    std::vector<double> r2(pd->nc);
    for(long l=0; l<pd->nc; ++l)
    r2[l] = crad[l]*crad[l];
    pd->dev->put(pd->oR,r2.data(),pd->nc);

    return true;
}

// dev_sort: the columns c0 ... c1-1 into the other set, by cells, those of a cell in the order they had
template<class REAL> void pic_f::dev_place(lexer *p, int c0, int c1)
{
    REAL *F = static_cast<REAL*>(pd->dev->numbers());
    const int a = pd->cur, b = 1-a, nz = p->knoz;
    const REAL *Xa = F+pd->oX[a];
    REAL *Xb = F+pd->oX[b], *Cb = F+pd->oC[b];
    const REAL *Ca = F+pd->oC[a];
    std::vector<int> at(nz+1);

    for(int c=c0; c<c1; ++c)
    {
        const long n0 = pd->col[c], n1 = pd->col[c+1];
        REAL *S = F+pd->oS[b]+2*long(c), *O = F+pd->oO[b]+long(c)*(nz+1);

        std::fill(at.begin(),at.end(),0);

        for(long l=n0; l<n1; ++l)
        ++at[pd->at[pd->list[l]]+1];

        for(int k=0; k<nz; ++k)
        at[k+1] += at[k];

        for(int k=0; k<=nz; ++k)
        O[k] = REAL(at[k]);

        S[0] = REAL(n0/4096);
        S[1] = REAL(n0%4096);

        for(long l=n0; l<n1; ++l)
        {
            const int n = pd->list[l], k = pd->at[n];
            const long m = n0+at[k]++;

            for(int d=0; d<4; ++d)
            Xb[4*m+d] = Xa[4*size_t(n)+d];

            Cb[6*m] = REAL(c);
            Cb[6*m+1] = REAL(k);
            for(int d=2; d<6; ++d)
            Cb[6*m+d] = Ca[6*size_t(n)+d];
        }
    }
}

// the particles 0 ... n-1 of the set in use sorted by cells: by columns first, then in each column. at(m,c,k) gives the
// column and k of one and may change its place in the cell; false: it is no longer there
template<class T> void pic_f::dev_sort(lexer *p, long n, T &&at)
{
    double t = cfd_device_clock::now();

    const long ncol = long(p->knox)*p->knoy;
    const int nt = host_par_on() && n>=131072 ? 48 : 1;     // parts of the threads
    std::vector<int> &in = pd->in, &num = pd->num;

    in.resize(n);
    pd->at.resize(n);
    pd->list.resize(n);
    pd->col.resize(ncol+1);
    filled(num,size_t(nt*ncol),0);

    host_par(nt,[&](int t0, int t1)
    {
        for(int q=t0; q<t1; ++q)
        {
        int *h = &num[q*ncol];

        for(long m=n*q/nt; m<n*(q+1)/nt; ++m)
        {
            int c = 0, k = 0;

            if(!at(m,c,k))
            {
            in[m] = -1;
            continue;
            }

            in[m] = c;
            pd->at[m] = k;
            ++h[c];
        }
        }
    });

    long sum = 0;
    for(long c=0; c<ncol; ++c)
    {
    pd->col[c] = sum;
        for(int q=0; q<nt; ++q)
        {
        const int m = num[q*ncol+c];
        num[q*ncol+c] = int(sum);
        sum += m;
        }
    }
    pd->col[ncol] = sum;

    host_par(nt,[&](int t0, int t1)
    {
        for(int q=t0; q<t1; ++q)
        {
        int *h = &num[q*ncol];

        for(long m=n*q/nt; m<n*(q+1)/nt; ++m)
        if(in[m]>=0)
        pd->list[h[in[m]]++] = int(m);
        }
    });

    // the columns, in parts with about the same number of particles
    const int nq = nt>1 ? 4*nt : 1;
    host_par(nq,[&](int q0, int q1)
    {
        auto from = [&](int q) { return q>=nq ? int(ncol) : (q<=0 ? 0 : int(std::lower_bound(pd->col.begin(),pd->col.begin()+ncol,sum*q/nq)-pd->col.begin())); };

        for(int q=q0; q<q1; ++q)
        if(pd->dev->precision()==2)
        dev_place<double>(p,from(q),from(q+1));
        else
        dev_place<float>(p,from(q),from(q+1));
    });

    pd->cur = 1-pd->cur;
    pd->np = sum;
    pd->devok = true;
    pd->moved = false;
    tick(pd->tbuild,t);
    ++pd->nbuild;
}

// the particles sorted again by the device, which knows where each of them goes (bGO, cfk_pgo). add: new ones, behind the others by
// columns, dev_set and their k done, from: the first of a column
bool pic_f::dev_regroup(lexer *p, cfd_host_par H, long add)
{
    double t = cfd_device_clock::now();
    const long ncol = long(p->knox)*p->knoy;
    const int a = pd->cur, b = 1-a;
    std::string err;

    H.aX0=int(pd->oX[a]); H.aED=int(pd->oC[a]); H.aRF=int(pd->oS[a]); H.aRX=int(pd->oO[a]);
    H.aSX=int(pd->oX[b]); H.aSY=int(pd->oC[b]); H.aTX=int(pd->oS[b]); H.aTY=int(pd->oO[b]);
    H.aTZ=int(pd->oT); H.aRY=int(pd->oE); H.aWX=int(pd->oL); H.aWY=int(pd->oM);
    H.bBAND=int(pd->bGO);
    H.ni=int(pd->np);
    H.first = add>0 ? 1 : 0;

    double u = t;
    pd->dev->launch(CFK_pleave,H);
    pd->dev->launch(CFK_pcount,H);

    if(!pd->dev->sync(err))
    return dev_broken(p,err);

    u = tick(pd->tk[CFK_pcount],u);

    pd->col.resize(ncol+1);
    long sum = 0;

    dev_with(0,[&](auto *F)
    {
        typedef typename std::remove_pointer<decltype(F)>::type REAL;
        const REAL *T = F+pd->oT;
        REAL *S = F+pd->oS[b];

        for(long c=0; c<ncol; ++c)
        {
        pd->col[c] = sum;
        S[2*c] = REAL(sum/4096);
        S[2*c+1] = REAL(sum%4096);
        sum += long(T[c]);
        }
        pd->col[ncol] = sum;
    });

    pd->dev->launch(CFK_pput,H);
    H.ni = int(sum);
    pd->dev->launch(CFK_pcopy,H);

    if(!pd->dev->sync(err))
    return dev_broken(p,err);

    tick(pd->tk[CFK_pcopy],u);

    pd->cur = b;
    pd->np = sum;
    pd->devok = true;
    pd->moved = pd->hostok = false;
    tick(pd->tbuild,t);
    ++pd->nbuild;
    return true;
}

// The displacements of the last kernel carried out and the particles sorted. one(q,m): the host does it for a particle the kernel
// did not take (m: its place on the device), false: it is gone. left: how many. in: new ones
template<class T> bool pic_f::dev_carry(lexer *p, cfd_host_par H, long long &left, const std::vector<pic_data> &in, T &&one)
{
    double t = cfd_device_clock::now();
    std::string err;
    H.bBAND = int(pd->bGO);
    pd->dev->launch(CFK_pgo,H);

    if(!pd->dev->sync(err))
    return dev_broken(p,err);

    double u = t;
    tick(pd->tk[CFK_pgo],u);

    unsigned char *go = pd->dev->bytes()+pd->bGO;
    const long np = pd->np;
    std::atomic<bool> far{false};
    std::mutex lock;
    pd->hostok = false;

    dev_with(0,[&](auto *F)
    {
        typedef typename std::remove_pointer<decltype(F)>::type REAL;
        REAL *C = F+pd->oC[pd->cur];

        host_range(np,[&](long s, long e)
        {
            std::vector<int> away;

            for(long m=s; m<e; ++m)
            {
            if(m+8<=e && none8(go+m))
            {
            m += 7;
            continue;
            }

            if(go[m]!=10)
            continue;

            pic_data q = dev_get(p,m);

            if(!one(q,m))
            {
            go[m] = 11;
            away.push_back(dev_number(m));
            continue;
            }

            int c, k;
            dev_set(p,m,q,c,k);

            const int c0 = int(C[6*m]), di = c/p->knoy-c0/p->knoy, dj = c%p->knoy-c0%p->knoy;
            C[6*m+1] = REAL(k);

            if(di<-1 || di>1 || dj<-1 || dj>1)
            {
            C[6*m] = REAL(c);
            go[m] = 12;
            far = true;
            }
            else
            go[m] = (unsigned char)(3*(di+1) + dj+1);
            }

            if(!away.empty())
            {
            std::lock_guard<std::mutex> g(lock);
            pd->spare.insert(pd->spare.end(),away.begin(),away.end());
            }
        });
    });

    tick(pd->tbuild,t);

    bool more = !in.empty();

    // one went further than to the next column: the sort of the host
    if(far)
    dev_with(pd->oC[pd->cur],[&](const auto *C)
    {
        dev_sort(p,np,[&](long m, int &c, int &k)
        {
            if(go[m]==11)
            return false;

            c = int(C[6*m]) + (go[m]<9 ? (go[m]/3-1)*p->knoy + go[m]%3-1 : 0);
            k = int(C[6*m+1]);
            return true;
        });
    });
    else
    {
    const long add = more ? dev_append(p,in) : 0;

    if(!dev_regroup(p,H,add))
    return false;

    if(add>0)
    {
    left = np+add-pd->np;
    return true;
    }
    }

    left = np-pd->np;

    if(more)
    dev_change(p,std::vector<size_t>(),std::vector<std::vector<pic_data> >(1,in));

    return true;
}

// new particles behind the others, by columns, for dev_regroup. 0: no room
long pic_f::dev_append(lexer *p, const std::vector<pic_data> &in)
{
    const long add = long(in.size()), ncol = long(p->knox)*p->knoy;

    if(pd->np+add>pd->cap || pd->nv+add>pd->cap)
    return 0;

    std::vector<std::pair<long,long> > by(add);

    for(long n=0; n<add; ++n)
    {
    const int i = std::min(std::max(cellat(p,0,in[n].x),0),p->knox-1);
    const int j = std::min(std::max(cellat(p,1,in[n].y),0),p->knoy-1);
    by[n] = std::make_pair(long(i)*p->knoy+j,n);
    }

    std::sort(by.begin(),by.end());

    std::vector<double> from(ncol+1,0.0);
    long m = pd->np;

    for(const auto &b : by)
    {
        int c, k;

        if(pd->spare.empty())
        dev_name(m,pd->used++,int(pd->nv++));
        else
        {
        dev_name(m,pd->spare.back(),int(pd->nv++));
        pd->spare.pop_back();
        }

        dev_set(p,m,in[b.second],c,k);
        dev_with(pd->oC[pd->cur]+6*m,[&](auto *C) { C[1] = k; });
        from[c+1] += 1.0;
        ++m;
    }

    for(long c=0; c<ncol; ++c)
    from[c+1] += from[c];
    pd->dev->put(pd->oE,from.data(),ncol+1);

    return add;
}

// f for each of those in the ghost cells and its number, in the threads
void pic_f::dev_ghosts(const std::function<void(pic_data&, size_t)> &f)
{
    const long n = long(pd->out.size()), part = 256;

    host_par_if(int((n+part-1)/part),n*64,[&](int b0, int b1)
    {
        for(long m=b0*part; m<std::min(n,b1*part); ++m)
        f(pd->out[m],size_t(m));
    });
}

std::vector<pic_data>& pic_f::dev_rows(lexer *p)
{
    if(dev_use(p) && pd->devok)
    {
    pd->hostok = false;
    return pd->out;
    }

    dev_host();
    return P;
}

// f for those in the ghost cells, which adds to cells within 3 of it: in the threads, by blocks of 8 cells of y, first the even, then
// the odd ones (the sums do not depend on the number of threads)
void pic_f::dev_beside(lexer *p, const std::function<void(const pic_data&)> &f)
{
    const int width = 8, nb = (p->knoy+width-1)/width;
    std::vector<std::vector<int> > in(nb);

    for(size_t n=0; n<pd->out.size(); ++n)
    in[std::min(std::max(cellat(p,1,pd->out[n].y),0),p->knoy-1)/width].push_back(int(n));

    for(int odd=0; odd<2; ++odd)
    host_par_if((nb+1-odd)/2,long(pd->out.size())*64,[&](int b0, int b1)
    {
        for(int b=b0; b<b1; ++b)
        for(int n : in[2*b+odd])
        f(pd->out[n]);
    });
}

// one for those in the ghost cells; false: it has left. in: those that have come into the domain
void pic_f::dev_outside(const std::function<bool(pic_data&)> &one, std::vector<pic_data> &in, long long &left)
{
    std::vector<pic_data> stay;
    std::vector<char> here(pd->out.size());
    dev_ghosts([&](pic_data &q, size_t n) { here[n] = one(q) ? 1 : 0; });

    for(size_t n=0; n<here.size(); ++n)
    {
        const pic_data &q = pd->out[n];

        if(here[n]==0)
        {
        ++left;
        continue;
        }

        if(outside(q.x))
        stay.push_back(q);
        else
        in.push_back(q);
    }

    pd->out.swap(stay);
}

// the particles of the cells i
void pic_f::dev_column(lexer *p, int i, long &n0, long &n1)
{
    n0 = pd->col[long(i)*p->knoy];
    n1 = pd->col[long(i+1)*p->knoy];
}

// the volume of the particles from x on, the edge of a cell
double pic_f::dev_behind(double x)
{
    lexer *p = pd->plex;
    int i = 0;

    while(i<p->knox && p->XP[i+marge]<x)
    ++i;

    double s = 0.0;

    for(long m=pd->col[long(i)*p->knoy]; m<pd->np; ++m)
    s += pd->vol[dev_number(m)];

    for(const pic_data &q : pd->out)
    if(q.x>=x)
    s += q.vol;

    return s;
}

pic_data pic_f::dev_rename(lexer *p, long m, const std::function<double(const pic_data&)> &name)
{
    const pic_data q = dev_get(p,m);
    pd->id[dev_number(m)] = name(q);
    return q;
}

// the number of the particle m of the device in the lists of the host (-1 - n: one the redistribution does not move)
int pic_f::dev_number(long m) const
{
    auto number = [](double hi, double lo) { return int(hi<0.0 ? -1.0-hi : hi)*4096 + int(lo); };

    if(pd->dev->precision()==2)
    {
    const double *C = static_cast<double*>(pd->dev->numbers())+pd->oC[pd->cur]+6*m;
    return number(C[2],C[3]);
    }

    const float *C = static_cast<float*>(pd->dev->numbers())+pd->oC[pd->cur]+6*m;
    return number(C[2],C[3]);
}

bool pic_f::dev_broken(lexer *p, const std::string &err)
{
    std::cout<<"N 60 "<<p->N60<<": "<<err<<" - the particles run on the CPU"<<std::endl;
    pd->failed = true;
    return false;
}

// the particle m of the device as one of the host
pic_data pic_f::dev_get(lexer *p, long m)
{
    pic_data q;

    dev_with(0,[&](auto *F)
    {
        const auto *X = F+pd->oX[pd->cur]+4*m, *C = F+pd->oC[pd->cur]+6*m, *V = F+pd->oV[pd->curv]+12*dev_vat(C);
        const int c = int(C[0]), i = c/p->knoy, j = c%p->knoy, k = int(C[1]);

        q.x = p->XN[i+marge] + double(X[0])*p->DXN[i+marge];
        q.y = p->YN[j+marge] + double(X[1])*p->DYN[j+marge];
        q.z = p->ZN[k+marge] + double(X[2])*p->DZN[k+marge];
        q.u = double(V[0]);
        q.v = double(V[1]);
        q.w = double(V[2]);
        for(int b=0; b<9; ++b)
        q.b[b] = double(V[3+b]);
    });

    q.xn[0] = q.x;
    q.xn[1] = q.y;
    q.xn[2] = q.z;
    const int n = dev_number(m);
    q.id = pd->id[n];
    q.vol = pd->vol[n];
    q.d = pd->drop[n];
    return q;
}

// the other way, with the column and k (not written to the cells: for the sort). One beyond the grid by rounding: its edge
void pic_f::dev_set(lexer *p, long m, const pic_data &q, int &c, int &k)
{
    const int i = std::min(std::max(cellat(p,0,q.x),0),p->knox-1);
    const int j = std::min(std::max(cellat(p,1,q.y),0),p->knoy-1);
    k = std::min(std::max(cellat(p,2,q.z),0),p->knoz-1);
    c = i*p->knoy+j;

    dev_with(0,[&](auto *F)
    {
        typedef typename std::remove_pointer<decltype(F)>::type REAL;
        REAL *X = F+pd->oX[pd->cur]+4*m, *V = F+pd->oV[pd->curv]+12*dev_vat(F+pd->oC[pd->cur]+6*m);

        X[0] = REAL(std::min(std::max((q.x-p->XN[i+marge])/p->DXN[i+marge],0.0),1.0));
        X[1] = REAL(std::min(std::max((q.y-p->YN[j+marge])/p->DYN[j+marge],0.0),1.0));
        X[2] = REAL(std::min(std::max((q.z-p->ZN[k+marge])/p->DZN[k+marge],0.0),1.0));
        X[3] = REAL(q.vol);
        V[0] = REAL(q.u);
        V[1] = REAL(q.v);
        V[2] = REAL(q.w);
        for(int b=0; b<9; ++b)
        V[3+b] = REAL(q.b[b]);
    });

    const int n = dev_number(m);
    pd->id[n] = q.id;
    pd->vol[n] = q.vol;
    pd->drop[n] = q.d;
}

// the number n for the particle m, its velocity at the place v
void pic_f::dev_name(long m, int n, int v)
{
    dev_with(pd->oC[pd->cur]+6*m,[&](auto *C)
    {
    C[2] = n/4096;
    C[3] = n%4096;
    C[4] = v/4096;
    C[5] = v%4096;
    });
}

// the particles on the device: taken from P if they are not
bool pic_f::dev_build(lexer *p)
{
    if(pd->devok)
    return true;

    std::string err;

    if(!dev_open(p) || !pd->dev->sync(err))
    return false;

    std::atomic<bool> bad{false}, open{false};

    each([&](size_t a, size_t b)
    {
        for(size_t n=a; n<b && !bad; ++n)
        {
        if((inflowsrc || outflowsrc) && outside(P[n].x))
        {
        open = true;
        continue;
        }

        const int i = cellat(p,0,P[n].x), j = cellat(p,1,P[n].y), k = cellat(p,2,P[n].z);

        if(i<0 || i>=p->knox || j<0 || j>=p->knoy || k<0 || k>=p->knoz)
        bad = true;
        }
    });

    // a particle beyond the grid: the host
    if(bad)
    return false;

    pd->id.resize(pd->cap);
    pd->vol.resize(pd->cap);
    pd->drop.resize(pd->cap);
    pd->spare.clear();
    pd->used = int(P.size());
    pd->nv = long(P.size());
    pd->out.clear();

    if(open)
    for(size_t n=0; n<P.size(); ++n)
    if(outside(P[n].x))
    {
    pd->out.push_back(P[n]);
    pd->spare.push_back(int(n));
    }

    dev_sort(p,long(P.size()),[&](long m, int &c, int &k)
    {
        if(open && outside(P[m].x))
        return false;

        dev_name(m,int(m),int(m));
        dev_set(p,m,P[m],c,k);
        return true;
    });

    return true;
}

// P is the one that is right
bool pic_f::dev_held() const
{
    return pd==nullptr || pd->hostok;
}

// P right, to be read
void pic_f::dev_pull()
{
    if(pd==nullptr || pd->hostok)
    return;

    double t = cfd_device_clock::now();
    lexer *p = pd->plex;

    P.resize(size_t(pd->np)+pd->out.size());
    std::copy(pd->out.begin(),pd->out.end(),P.begin()+pd->np);

    host_range(pd->np,[&](long a, long b)
    {
    for(long m=a; m<b; ++m)
    P[m] = dev_get(p,m);
    });

    pd->hostok = true;
    tick(pd->tread,t);
}

// P right, to be changed: the device takes the particles from it again
void pic_f::dev_host()
{
    dev_pull();

    if(pd!=nullptr)
    pd->devok = pd->moved = false;
}

std::vector<pic_data> pic_f::dev_copy()
{
    if(pd==nullptr || pd->hostok)
    return P;

    std::vector<pic_data> Q(size_t(pd->np));
    for(long m=0; m<pd->np; ++m)
    Q[m] = dev_get(pd->plex,m);
    Q.insert(Q.end(),pd->out.begin(),pd->out.end());
    return Q;
}

// by the displacement d in the grid: the place x in the cell i of n cells of widths w. false: not within the grid
namespace
{
template<class REAL> bool step_cell(REAL &x, double d, int &i, int n, const double *w)
{
    double f = double(x) + d/w[i];

    while(f>=1.0)
    {
        if(i+1>=n)
        return false;

        f = (f-1.0)*w[i]/w[i+1];
        ++i;
    }

    while(f<0.0)
    {
        if(i<=0)
        return false;

        f = 1.0 + f*w[i]/w[i-1];
        --i;
    }

    x = REAL(f);

    if(x>=REAL(1) && i+1<n)
    {
    x = REAL(0);
    ++i;
    }

    return !(i==0 && x<=REAL(0)) && !(i==n-1 && x>=REAL(1));
}
}

// the water of the particles per cell (pic_f::phi_deep)
const std::vector<double>* pic_f::dev_water(lexer *p)
{
    if(!dev_use(p) || !dev_build(p))
    return nullptr;

    cfd_host_par H;
    dev_par(p,H);

    if(!dev_run(p,CFK_pwater,H))
    return nullptr;

    pd->vc.resize(pd->nc);
    pd->dev->get(pd->oOUT,pd->vc.data(),pd->nc);
    return &pd->vc;
}

// the cells with a solid in one of the 27 cells around them: their particles are for the host
void pic_f::dev_near(lexer *p, fdm *a)
{
    if(pd->near && cfd_geometry_fixed(p))
    return;

    unsigned char *near = pd->dev->bytes()+pd->bNEAR;
    const int nx = p->knox, ny = p->knoy, nz = p->knoz;
    const bool ts = p->solidread>0, tt = p->toporead>0 || intopo;
    double h = 0.0;

    for(int i=0; i<nx; ++i)
    h = std::max(h,p->DXN[i+marge]);

    std::vector<unsigned char> m(size_t(pd->nf),0);
    std::atomic<bool> any{false};

    host_par_if(nx+2,pd->nf,[&](int i0, int i1)
    {
    for(int i=i0-1; i<i1-1; ++i)
    for(int j=-1; j<=ny; ++j)
    for(int k=-1; k<=nz; ++k)
    {
        const int q = cell_index(p,i,j,k);
        const bool in = i>=0 && i<nx && j>=0 && j<ny && k>=0 && k<nz;

        if((in && p->flag4[q]<0) || (ts && a->solid.V[q]<=1.001*h) || (tt && a->topo.V[q]<=1.001*h))
        {
        m[q] = 1;
        any = true;
        }
    }
    });

    const int si = p->jmax*p->kmax, sj = p->kmax;

    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<ny; ++j)
    for(int k=0; k<nz; ++k)
    {
        int f = 0;

        if(any)
        {
        const unsigned char *q = &m[cell_index(p,i,j,k)];
        for(int di=-1; di<=1; ++di)
        for(int dj=-1; dj<=1; ++dj)
        for(int dk=-1; dk<=1; ++dk)
        f |= q[di*si+dj*sj+dk];
        }

        near[lid(p,i,j,k)] = (unsigned char)(f);
    }
    });

    pd->near = true;
}

void pic_f::dev_par(lexer *p, cfd_host_par &H)
{
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.jdir=1; H.mg=marge;
    H.pi=3.14159265358979;
    H.ni=int(pd->np);
    H.aX0=int(pd->oX[pd->cur]); H.aED=int(pd->oC[pd->cur]); H.aXI=int(pd->oV[pd->curv]); H.aYO=int(pd->oD);
    H.aRF=int(pd->oS[pd->cur]); H.aRX=int(pd->oO[pd->cur]); H.aVI=int(pd->oR);
    H.aU=int(pd->oU[0]); H.aV=int(pd->oU[1]); H.aW=int(pd->oU[2]);
    H.aUC=int(pd->oW[0]); H.aVC=int(pd->oW[1]); H.aWC=int(pd->oW[2]);
    H.aPHI=int(pd->oPHI); H.aOUT=int(pd->oOUT);
    H.bFLAG=int(pd->bNEAR);
    H.aN0=int(pd->oN[0]); H.aN1=int(pd->oN[1]); H.aN2=int(pd->oN[2]);
    H.aP0=int(pd->oP[0]); H.aP1=int(pd->oP[1]); H.aP2=int(pd->oP[2]);
}

bool pic_f::dev_run(lexer *p, int kernel, const cfd_host_par &H)
{
    double t = cfd_device_clock::now();
    std::string err;
    pd->dev->launch(kernel,H);

    if(!pd->dev->sync(err))
    return dev_broken(p,err);

    tick(pd->tk[kernel],t);
    tick(pd->tkern,t);
    return true;
}

// the numbers of the device from off, REAL(double) or double(REAL) as its precision needs it
template<class T> void pic_f::dev_with(long off, T &&f)
{
    if(pd->dev->precision()==2)
    f(static_cast<double*>(pd->dev->numbers())+off);
    else
    f(static_cast<float*>(pd->dev->numbers())+off);
}

// particles to faces: the sums of the three components (pic_f::p2g_sums)
bool pic_f::dev_faces(lexer *p)
{
    if(!dev_use(p) || !dev_build(p))
    return false;

    double t;
    cfd_host_par H;
    dev_par(p,H);
    H.i0 = H.j0 = H.k0 = -1;
    H.ni = p->knox+2;
    H.nj = p->knoy+2;
    H.q1 = 1.0e20;

    // (not in the air above all particles)
    const int klast = std::min(p->knoz,dev_top(p)+1);
    H.nk = klast+2;

    for(int c=0; c<3; ++c)
    {
        H.ipol = c;

        if(!dev_run(p,CFK_pface,H))
        return false;

        t = cfd_device_clock::now();
        std::vector<double> *to[4] = {&gsw[c],&gsv[c],&glo[c],&ghi[c]};
        const double none[4] = {0.0,0.0,1.0e20,-1.0e20};

        // the kernel writes the faces from -1 to knox etc.; no particle reaches those beyond
        for(int n=0; n<4; ++n)
        {
        to[n]->resize(pd->nf);
        double *h = to[n]->data();

        dev_with(pd->oOUT+n*pd->nf,[&](const auto *D)
        {
            host_par_if(p->imax,pd->nf,[&](int i0, int i1)
            {
            for(int i=i0; i<i1; ++i)
            for(int j=0; j<p->jmax; ++j)
            {
            const int ci = i+p->imin, cj = j+p->jmin;
            const long q = (long(i)*p->jmax+j)*p->kmax;
            const bool in = ci>=-1 && ci<=p->knox && cj>=-1 && cj<=p->knoy;

            for(int k=0; k<p->kmax; ++k)
            h[q+k] = in && k+p->kmin>=-1 && k+p->kmin<=klast ? double(D[q+k]) : none[n];
            }
            });
        });
        }

        tick(pd->tread,t);
    }

    return true;
}

// faces to particles, and the displacements of the step (pic_f::g2p, move_all)
bool pic_f::dev_g2p(lexer *p, fdm *a, double dtv)
{
    // (the drops of pic_air on their own within the water: on the host)
    if(inair || !dev_use(p) || !dev_build(p))
    return false;

    dev_near(p,a);

    double t = cfd_device_clock::now();
    field *U[3] = {uw,vw,ww};

    for(int c=0; c<3; ++c)
    pd->dev->put(pd->oU[c],U[c]->V,pd->nf);
    pd->dev->put(pd->oPHI,a->phi.V,pd->nf);
    tick(pd->tsend,t);

    const double far = -2.0*p->DXM;

    cfd_host_par H;
    dev_par(p,H);
    H.q0 = far+1.0e-4*p->DXM;
    H.q1 = p->dt;
    H.aDX = int(pd->oV[1-pd->curv]);

    if(!dev_run(p,CFK_pmove,H))
    return false;

    // the velocities are in the order of the particles again
    pd->curv = 1-pd->curv;
    pd->nv = pd->np;

    t = cfd_device_clock::now();
    std::atomic<long> nh{0};
    pd->hostok = false;

    dev_with(0,[&](auto *F)
    {
        typedef typename std::remove_pointer<decltype(F)>::type REAL;
        REAL *V = F+pd->oV[pd->curv];
        const REAL *D = F+pd->oD;

        host_range(pd->np,[&](long s, long e)
        {
            long h = 0;

            for(long m=s; m<e; ++m)
            if(D[4*m+3]!=0)
            {
            pic_data q = dev_get(p,m);
            g2p_one(p,a,q,dtv,far);

            REAL *v = V+12*m;
            v[0] = REAL(q.u);
            v[1] = REAL(q.v);
            v[2] = REAL(q.w);
            for(int b=0; b<9; ++b)
            v[3+b] = REAL(q.b[b]);
            ++h;
            }

            nh += h;
        });
    });

    dev_ghosts([&](pic_data &q, size_t) { g2p_one(p,a,q,dtv,far); });

    pd->nhost += nh+long(pd->out.size());
    pd->moved = true;
    tick(pd->tread,t);
    return true;
}

// the displacements of dev_g2p, and the particles sorted again. left: those that left the domain
bool pic_f::dev_move(lexer *p, fdm *a, long long &left)
{
    if(pd==nullptr || !pd->moved || !pd->devok)
    return false;

    cfd_host_par H;
    dev_par(p,H);
    H.first = 0;

    // those in the ghost cells of the boundary, which may come in, and those that go there
    std::vector<pic_data> in, away;
    std::mutex lock;
    long long gone = 0;
    dev_outside([&](pic_data &q) { return move_one(p,a,q); },in,gone);

    const bool done = dev_carry(p,H,left,in,[&](pic_data &q, long)
    {
        if(!move_one(p,a,q))
        return false;

        if(!outside(q.x))
        return true;

        std::lock_guard<std::mutex> g(lock);
        away.push_back(q);
        return false;
    });

    left += gone-(long long)(away.size());

    if(!pd->devok)
    P.insert(P.end(),away.begin(),away.end());
    else
    pd->out.insert(pd->out.end(),away.begin(),away.end());

    return done;
}

// the highest cell with a particle, in each column too (-1: none)
int pic_f::dev_top(lexer *p)
{
    const int ncol = p->knox*p->knoy, nz = p->knoz;
    std::atomic<int> all{-1};
    pd->top.resize(ncol);

    dev_with(pd->oO[pd->cur],[&](const auto *O)
    {
        host_range(long(ncol),[&](long s, long e)
        {
            int most = -1;

            for(long c=s; c<e; ++c)
            {
                const auto *o = O+c*(nz+1);
                int k = nz-1;

                while(k>=0 && o[k]==o[nz])
                --k;

                pd->top[c] = k;
                most = std::max(most,k);
            }

            int old = all;
            while(most>old && !all.compare_exchange_weak(old,most)) {}
        });
    });

    return all;
}

// the sums of the water fraction at the cells that are not deep in the water (pic_f::phi_band)
bool pic_f::dev_fraction(lexer *p, std::vector<double> &sw, int reach)
{
    if(!dev_use(p) || !dev_build(p))
    return false;

    double t = cfd_device_clock::now();
    const int nx = p->knox, ny = p->knoy, nz = p->knoz;

    // the list of these cells, without those out of reach of all particles
    dev_top(p);
    std::vector<int> &num = pd->num, &cells = pd->cells;
    filled(num,size_t(nx+1),0);

    auto list = [&](int i, auto &&f)
    {
        for(int j=0; j<ny; ++j)
        {
            int k1 = -1;

            for(int a=std::max(0,i-reach); a<=std::min(nx-1,i+reach); ++a)
            for(int b=std::max(0,j-reach); b<=std::min(ny-1,j+reach); ++b)
            k1 = std::max(k1,pd->top[a*ny+b]);

            if(k1<0)
            continue;

            for(int k=0; k<=std::min(nz-1,k1+reach); ++k)
            {
            const int l = lid(p,i,j,k);

            if(crad[l]>0.0 && (deep.empty() || !deep[l]))
            f(l);
            }
        }
    };

    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    {
    int m = 0;
    list(i,[&](int) { ++m; });
    num[i+1] = m;
    }
    });

    for(int i=0; i<nx; ++i)
    num[i+1] += num[i];

    cells.resize(num[nx]);

    dev_with(pd->oQ,[&](auto *Q)
    {
        planes(p,[&](int i0, int i1)
        {
        for(int i=i0; i<i1; ++i)
        {
        int m = num[i];
        list(i,[&](int l) { cells[m] = l; Q[2*size_t(m)] = l/nz; Q[2*size_t(m)+1] = l%nz; ++m; });
        }
        });
    });
    tick(pd->tsend,t);

    cfd_host_par H;
    dev_par(p,H);
    H.n56 = reach;
    H.aXP = int(pd->oQ);
    H.ni = num[nx];
    H.i0 = inflowsrc ? 1 : 0;
    H.j0 = outflowsrc ? 1 : 0;

    if(H.ni>0 && !dev_run(p,CFK_pfrac,H))
    return false;

    t = cfd_device_clock::now();
    host_range(long(sw.size()),[&](long s, long e) { std::fill(sw.begin()+s,sw.begin()+e,0.0); });

    dev_with(pd->oOUT,[&](const auto *D)
    {
        host_range(long(cells.size()),[&](long s, long e)
        {
        for(long m=s; m<e; ++m)
        sw[cells[m]] = double(D[m]);
        });
    });
    tick(pd->tread,t);
    return true;
}

// the volume of the particles at the cell centres (pic_f::volume_density)
bool pic_f::dev_density(lexer *p, std::vector<double> &r)
{
    if(!dev_use(p) || !dev_build(p))
    return false;

    cfd_host_par H;
    dev_par(p,H);

    if(!dev_run(p,CFK_pdens,H))
    return false;

    double t = cfd_device_clock::now();
    pd->dev->get(pd->oOUT,r.data(),pd->nc);
    tick(pd->tread,t);
    return true;
}

// the particles by the displacement in uo, vo, wo (pic_f::volume_move)
bool pic_f::dev_shift(lexer *p, fdm *a)
{
    if(!dev_use(p) || !dev_build(p))
    return false;

    dev_near(p,a);

    double t = cfd_device_clock::now();
    field *U[3] = {uw,vw,ww}, *W[3] = {uo,vo,wo};

    for(int c=0; c<3; ++c)
    {
    pd->dev->put(pd->oU[c],U[c]->V,pd->nf);
    pd->dev->put(pd->oW[c],W[c]->V,pd->nf);
    }
    tick(pd->tsend,t);

    cfd_host_par H;
    dev_par(p,H);
    H.q0 = 0.5*p->DXM;

    // the change of the velocity to the other set, which is free
    const long oDV = pd->oV[1-pd->curv];
    H.aXI = int(oDV);

    if(!dev_run(p,CFK_pshift,H))
    return false;

    dev_par(p,H);
    H.first = 1;
    H.aDX = int(oDV);
    long long left = 0;
    std::vector<pic_data> in;
    dev_outside([&](pic_data &q) { volume_move_one(p,a,q); return true; },in,left);
    return dev_carry(p,H,left,in,[&](pic_data &q, long) { volume_move_one(p,a,q); return true; });
}

// the relaxation zones (pic_f::zone_stretch): z to zn(g,z) in the columns of the zones, sorted in the column
bool pic_f::dev_stretch(lexer *p, fdm *a)
{
    if(!dev_use(p) || !dev_build(p))
    return false;

    dev_near(p,a);

    double t = cfd_device_clock::now();
    const unsigned char *near = pd->dev->bytes()+pd->bNEAR;
    const int nz = p->knoz;
    pd->hostok = false;

    dev_with(0,[&](auto *F)
    {
    typedef typename std::remove_pointer<decltype(F)>::type REAL;
    REAL *X = F+pd->oX[pd->cur], *C = F+pd->oC[pd->cur];

    planes(p,[&](int i0, int i1)
    {
    std::vector<int> at(nz+1), to;
    std::vector<REAL> T;

    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
        const int c = i*p->knoy+j;

        if(zcol.empty() || !zcol[c])
        continue;

        const size_t g = size_t(i+p->origin_i)*p->gknoy + (j+p->origin_j);
        const double ep = etap[g], zb = zbot[g];

        if(ep>1.0e29 || etar[g]>1.0e29 || zb>1.0e29 || ep-zb<=0.0 || etar[g]-zb<=0.0)
        continue;

        const double er = std::max(ep-0.5*p->DXM, std::min(ep+0.5*p->DXM, etar[g]));
        const long n0 = pd->col[c], n1 = pd->col[c+1];
        bool any = false;

        for(long m=n0; m<n1; ++m)
        {
            int k = int(C[6*m+1]);
            const double z = p->ZN[k+marge] + double(X[4*m+2])*p->DZN[k+marge];

            // a drop above the surface is not part of the column
            if(z>ep+p->DXM)
            continue;

            const double zn = zb + (z-zb)*(er-zb)/(ep-zb);
            REAL x = X[4*m+2];
            int kn = k;

            if(!step_cell(x,zn-z,kn,nz,p->DZN+marge))
            continue;

            if((near[long(c)*nz+k] || near[long(c)*nz+kn])
            && blocked(p,a,p->XN[i+marge]+double(X[4*m])*p->DXN[i+marge],p->YN[j+marge]+double(X[4*m+1])*p->DYN[j+marge],zn))
            continue;

            X[4*m+2] = x;

            if(kn!=k)
            {
            C[6*m+1] = REAL(kn);
            any = true;
            }
        }

        if(!any)
        continue;

        // those of the column by k again
        const long n = n1-n0;
        std::fill(at.begin(),at.end(),0);
        for(long m=n0; m<n1; ++m)
        ++at[int(C[6*m+1])+1];
        for(int k=0; k<nz; ++k)
        at[k+1] += at[k];

        REAL *O = F+pd->oO[pd->cur]+long(c)*(nz+1);
        for(int k=0; k<=nz; ++k)
        O[k] = REAL(at[k]);

        T.resize(size_t(n)*8);
        to.resize(n);

        for(long m=0; m<n; ++m)
        {
        to[m] = at[int(C[6*(n0+m)+1])]++;
        std::copy(X+4*(n0+m),X+4*(n0+m)+4,T.begin()+8*m);
        std::copy(C+6*(n0+m)+2,C+6*(n0+m)+6,T.begin()+8*m+4);
        }

        for(long m=0; m<n; ++m)
        {
        const long q = n0+to[m];
        std::copy(T.begin()+8*m,T.begin()+8*m+4,X+4*q);
        std::copy(T.begin()+8*m+4,T.begin()+8*m+8,C+6*q+2);
        }

        for(int k=0; k<nz; ++k)
        for(long q=n0+long(O[k]); q<n0+long(O[k+1]); ++q)
        C[6*q+1] = REAL(k);
    }
    });
    });

    tick(pd->tbuild,t);
    return true;
}

// the particles of a cell, n0 ... n1-1
void pic_f::dev_cell(lexer *p, int l, long &n0, long &n1)
{
    n0 = pd->first(l/p->knoz,l%p->knoz,p->knoz);
    n1 = pd->first(l/p->knoz,l%p->knoz+1,p->knoz);
}

double pic_f::dev_id(long m) const
{
    return pd->id[dev_number(m)];
}

// the place in the cell
void pic_f::dev_in(long m, double *x)
{
    dev_with(pd->oX[pd->cur]+4*m,[&](auto *X)
    {
    for(int d=0; d<3; ++d)
    x[d] = double(X[d]);
    });
}

// the reseeding: those of drop (ascending) away, those of made in
void pic_f::dev_change(lexer *p, const std::vector<size_t> &drop, const std::vector<std::vector<pic_data> > &made)
{
    size_t add = 0;
    for(const auto &f : made)
    add += f.size();

    if(drop.empty() && add==0)
    return;

    std::vector<pic_data> in;
    for(const auto &f : made)
    in.insert(in.end(),f.begin(),f.end());

    // no room: by way of P
    if(add>0 && dev_append(p,in)==0)
    {
        dev_host();

        for(size_t r=drop.size(); r-->0;)
        {
        P[drop[r]] = P.back();
        P.pop_back();
        }

        P.insert(P.end(),in.begin(),in.end());
        return;
    }

    unsigned char *go = pd->dev->bytes()+pd->bGO;
    host_range(pd->np,[&](long s, long e) { std::fill(go+s,go+e,(unsigned char)(4)); });

    for(size_t q : drop)
    {
    go[q] = 11;
    pd->spare.push_back(dev_number(long(q)));
    }

    cfd_host_par H;
    dev_par(p,H);
    dev_regroup(p,H,long(add));
}

// the redistribution (pic_f::redistribute) with its kernels
bool pic_f::dev_redistribute(lexer *p, fdm *a, int iters, int reach)
{
    if(inair || !dev_use(p) || !dev_build(p))
    return false;

    dev_near(p,a);

    double t = cfd_device_clock::now();
    field *U[3] = {uw,vw,ww};

    for(int c=0; c<3; ++c)
    pd->dev->put(pd->oU[c],U[c]->V,pd->nf);
    pd->dev->put(pd->oPHI,a->phi.V,pd->nf);
    tick(pd->tsend,t);

    cfd_host_par H;
    dev_par(p,H);
    H.bBAND = int(pd->bGO);

    if(!dev_run(p,CFK_pmobile,H))
    return false;

    t = cfd_device_clock::now();
    const unsigned char *go = pd->dev->bytes()+pd->bGO;

    dev_with(pd->oC[pd->cur],[&](auto *C)
    {
        host_range(pd->np,[&](long s, long e)
        {
            for(long m=s; m<e; ++m)
            if(go[m]==10 && !redist_mobile(p,a,dev_get(p,m)))
            C[6*m+2] = -1-C[6*m+2];
        });
    });
    tick(pd->tread,t);

    bool done = true;

    // the particles in the ghost cells of the boundary, which do not move, and their images: by y and z, for those next to them
    const int fm = fmarg, nyg = p->knoy+2*fm, nzg = p->knoz+2*fm;
    std::vector<double> R;
    std::vector<int> head, next;
    bool low = false, high = false;

    if(!pd->out.empty())
    {
        head.assign(size_t(nyg)*nzg,-1);

        auto add = [&](double x, double y, double z)
        {
            const int cj = std::min(std::max(cellat(p,1,y),-fm),p->knoy+fm-1)+fm;
            const int ck = std::min(std::max(cellat(p,2,z),-fm),p->knoz+fm-1)+fm;
            int &h = head[size_t(cj)*nzg+ck];
            next.push_back(h);
            h = int(next.size())-1;
            R.push_back(x);
            R.push_back(y);
            R.push_back(z);
        };

        for(const pic_data &q : pd->out)
        {
        add(q.x,q.y,q.z);
        redist_images(p,q.x,q.y,q.z,true,add);
        low = low || q.x<xglo_s;
        high = high || q.x>=xglo_e;
        }
    }

    auto beside = [&](const pic_data &q, double *f)
    {
        const int ci = std::min(std::max(cellat(p,0,q.x),0),p->knox-1);
        const int cj = std::min(std::max(cellat(p,1,q.y),0),p->knoy-1);
        const int ck = std::min(std::max(cellat(p,2,q.z),0),p->knoz-1);

        if(R.empty() || (ci>=reach && ci<p->knox-reach))
        return;

        const double re = crad[lid(p,ci,cj,ck)]/double(npd), re2 = re*re;

        for(int j=std::max(cj-reach,-fm); j<=std::min(cj+reach,p->knoy+fm-1); ++j)
        for(int k=std::max(ck-reach,-fm); k<=std::min(ck+reach,p->knoz+fm-1); ++k)
        for(int n=head[size_t(j+fm)*nzg+k+fm]; n>=0; n=next[n])
        {
            const double rx = R[3*n]-q.x, ry = R[3*n+1]-q.y, rz = R[3*n+2]-q.z;
            const double r2 = rx*rx + ry*ry + rz*rz;

            if(r2>=re2 || r2<1.0e-24*re2)
            continue;

            const double t = 1.0-r2/re2, w = t*t*t/std::sqrt(r2);
            f[0] += w*rx;
            f[1] += w*ry;
            f[2] += w*rz;
        }
    };

    for(int it=0; it<iters && done; ++it)
    {
        // the change of the velocity to the other set, which is free
        dev_par(p,H);
        H.n56 = reach;
        H.q0 = 1.0/(double(npd)*double(npd));
        H.q1 = p->F79;
        H.i0 = inflowsrc ? 1 : 0;
        H.j0 = outflowsrc ? 1 : 0;
        H.k0 = low ? 1 : 0;
        H.nk = high ? 1 : 0;
        H.aDX = int(pd->oV[1-pd->curv]);
        H.first = 1;

        if(!dev_run(p,CFK_ppair,H))
        return false;

        const long oD = pd->oD;
        long long left = 0;

        done = dev_carry(p,H,left,std::vector<pic_data>(),[&](pic_data &q, long m)
        {
            double f[3] = {0.0,0.0,0.0}, d[3];
            bool still = false;

            dev_with(pd->oC[pd->cur]+6*m,[&](const auto *C) { still = C[2]<0; });

            if(still)
            return true;

            dev_with(oD+4*m,[&](const auto *D)
            {
            for(int c=0; c<3; ++c)
            f[c] = double(D[c]);
            });

            beside(q,f);

            const double x = q.x, y = q.y, z = q.z;
            redist_shift(p,a,q,f,d);

            if(redist_to(p,a,q,d))
            redist_velocity(p,q,x,y,z);
            return true;
        });
    }

    t = cfd_device_clock::now();
    dev_with(pd->oC[pd->cur],[&](auto *C)
    {
        host_range(pd->np,[&](long s, long e)
        {
            for(long m=s; m<e; ++m)
            if(C[6*m+2]<0)
            C[6*m+2] = -1-C[6*m+2];
        });
    });
    tick(pd->tread,t);

    return done;
}

void pic_f::dev_say(const char *what, const std::vector<double> &d, const std::vector<double> &h)
{
    double m = 0.0, v = 0.0;

    for(size_t n=0; n<h.size() && n<d.size(); ++n)
    if(std::fabs(h[n])<1.0e19)
    {
    m = std::max(m,std::fabs(d[n]-h[n]));
    v = std::max(v,std::fabs(h[n]));
    }

    say(what,m,v);
}

// the largest difference of the particles to those of Q, positions, velocities, gradients
void pic_f::dev_say(const char *what, std::vector<pic_data> D, std::vector<pic_data> Q)
{
    auto less = [](const pic_data &a, const pic_data &b) { return a.id<b.id; };
    std::sort(D.begin(),D.end(),less);
    std::sort(Q.begin(),Q.end(),less);

    double m[3] = {0.0,0.0,0.0}, v[3] = {0.0,0.0,0.0};

    if(D.size()!=Q.size())
    {
    std::cout<<"PIC check "<<what<<": "<<D.size()<<" particles, host "<<Q.size()<<std::endl;
    return;
    }

    for(size_t n=0; n<Q.size(); ++n)
    for(int c=0; c<15; ++c)
    {
    const double a = c<3 ? (&D[n].x)[c] : (c<6 ? (&D[n].u)[c-3] : D[n].b[c-6]), b = c<3 ? (&Q[n].x)[c] : (c<6 ? (&Q[n].u)[c-3] : Q[n].b[c-6]);
    const int g = c<3 ? 0 : (c<6 ? 1 : 2);
    m[g] = std::max(m[g],std::fabs(a-b));
    v[g] = std::max(v[g],std::fabs(b));
    }

    std::cout<<"PIC check "<<what<<": device - host position "<<m[0]<<" m, velocity "<<m[1]<<" of "<<v[1]<<", gradient "<<m[2]<<" of "<<v[2]<<std::endl;
}

void pic_f::dev_time(lexer *p, long steps)
{
    if(pd==nullptr || pd->dev==nullptr || steps<=0)
    return;

    const double s = double(steps);
    std::cout<<"PIC time on the device: per step sort "<<pd->tbuild/s<<" ("<<double(pd->nbuild)/s<<" times) + send "<<pd->tsend/s
             <<" + kernels "<<pd->tkern/s<<" + read "<<pd->tread/s<<" s; particles left to the host "<<double(pd->nhost)/s<<std::endl;

    const char *name[CFK_N] = {
#define CFK_NAME(n) #n,
    CFK_KERNELS(CFK_NAME)
#undef CFK_NAME
    };

    std::cout<<"PIC kernels: per step";
    for(int k=0; k<CFK_N; ++k)
    if(pd->tk[k]>0.0)
    {
    std::cout<<" "<<name[k]<<" "<<pd->tk[k]/s;
    pd->tk[k] = 0.0;
    }
    std::cout<<" s"<<std::endl;

    pd->tbuild = pd->tsend = pd->tkern = pd->tread = 0.0;
    pd->nbuild = pd->nhost = 0;
}
