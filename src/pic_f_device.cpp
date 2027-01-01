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
#include<cstdlib>
#include<iostream>
#include<type_traits>

// N 60 on one rank: the loops over the particles by the kernels of a device (cfk_pmove to cfk_ppair, cfd_device_kernels.h).
//
// The particles stay on the host in double precision (pic_f::P), so everything without a kernel works as before: solids, drops,
// reseeding, output. For the kernels they are sorted by cells into the memory of the device (dev_build), each with its cell and
// its place in it, which keeps the digits of single precision. What comes back are displacements and velocities, added
// to the positions in double. A particle a kernel cannot do (next to a solid, in the air away from the water, out of the
// grid) is marked and done by the function of the host.
//
// Not with: 2D, F 81 2, FLIP, floating bodies, inflow and outflow with particles, porous layers, periodic sides, mesh refinement.
// These run in the threads of the host. REEF3D_CFD_DEVICE_PIC=0: all of it. REEF3D_CFD_DEVICE_PIC_CHECK=1: the host does every
// loop too, and the largest differences are printed.

struct pic_dev
{
    cfd_device *dev = nullptr;
    bool failed = false, checked = false, usable = false;
    long cap = 0, nf = 0, nc = 0;
    long oX=0, oC=0, oV=0, oD=0, oS=0, oO=0, oR=0, oU[3]={0,0,0}, oW[3]={0,0,0}, oPHI=0, oOUT=0, oN[3]={0,0,0}, oP[3]={0,0,0};
    long bNEAR=0, bSKIP=0;

    bool fresh = false;             // the particles on the device are those of the host, with their places
    bool moved = false;             // the displacements of the step are there (dev_g2p)
    bool near = false;              // the cells next to solids are marked
    std::vector<int> at, list, idx; // k of a particle; the particles by columns; the particle at a place of the device
    std::vector<long> col;          // the first particle of a column
    std::vector<double> pos;        // dev_build: the place in the cell and the volume, in the precision of the device
    std::vector<double> vol;        // the volume in double: four of eight particles are half of a cell in pic_f::phi_deep, no digit less
    std::vector<int> in, num;       // dev_build: the column of a particle, the particles of each part in the columns
    std::vector<double> vc;         // the water of the particles per cell

    // REEF3D_CFD_DEVICE_TIME=1
    double tbuild=0.0, tsend=0.0, tkern=0.0, tread=0.0;
    long nbuild=0, nhost=0;
};

namespace
{
bool pic_check()
{
    static const bool v = [](){const char *e=getenv("REEF3D_CFD_DEVICE_PIC_CHECK"); return e!=nullptr && e[0]=='1';}();
    return v;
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

void pic_f::dev_stale()
{
    if(pd!=nullptr)
    pd->fresh = pd->moved = false;
}

bool pic_f::dev_check() const
{
    return pic_check();
}

bool pic_f::dev_use(lexer *p)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_PIC"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || p->N60<=0 || p->M10!=1 || amr || patch || porous || P.empty())
    return false;

    if(pd==nullptr)
    pd = new pic_dev;

    if(!pd->checked)
    {
        pd->checked = true;
        pd->usable = p->j_dir==1 && p->N40==5 && single && apic && p->F77==1 && p->X10==0 && !pic_dem_bodies(p) && !inflowsrc && !outflowsrc
                     && !wavein && !per[0] && !per[1] && !per[2] && p->knox>=8 && p->knoy>=8 && p->knoz>=8;
    }

    return pd->usable && !pd->failed;
}

// the arrays, for the particles there are and a fifth more
bool pic_f::dev_open(lexer *p)
{
    const long np = long(P.size());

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

    pd->oX = take(4*pd->cap);
    pd->oC = take(2*pd->cap);
    pd->oV = take(12*pd->cap);
    pd->oD = take(4*pd->cap);
    pd->oS = take(2*ncol);
    pd->oO = take(ncol*(p->knoz+1));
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
    pd->bSKIP = pd->nc;
    pd->dev->build(o,2*pd->nc);
    pd->fresh = pd->moved = pd->near = false;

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

// the particles of the columns c0 ... c1-1 by cells on the device: list has them by columns, col the first of each
template<class REAL> void pic_f::dev_place(lexer *p, int c0, int c1)
{
    REAL *F = static_cast<REAL*>(pd->dev->numbers());
    const REAL *from = reinterpret_cast<const REAL*>(pd->pos.data());
    const int nz = p->knoz;
    std::vector<int> at(nz+1);

    for(int c=c0; c<c1; ++c)
    {
        const long n0 = pd->col[c], n1 = pd->col[c+1];
        REAL *S = F+pd->oS+2*long(c), *O = F+pd->oO+long(c)*(nz+1);
        double *w = &pd->vc[long(c)*nz];

        std::fill(at.begin(),at.end(),0);
        std::fill(w,w+nz,0.0);

        for(long m=n0; m<n1; ++m)
        ++at[pd->at[pd->list[m]]+1];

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
            const REAL *q = from+4*size_t(n);
            REAL *X = F+pd->oX+4*m, *C = F+pd->oC+2*m;

            pd->idx[m] = n;
            w[k] += pd->vol[n];
            X[0] = q[0];
            X[1] = q[1];
            X[2] = q[2];
            X[3] = q[3];
            C[0] = REAL(c);
            C[1] = REAL(k);
        }
    }
}

// the particles sorted by cells, those of a cell in the order of P: by columns first, then in each column
bool pic_f::dev_build(lexer *p)
{
    if(pd->fresh && pd->idx.size()==P.size())
    return true;

    std::string err;

    if(!dev_open(p) || !pd->dev->sync(err))
    return false;

    double t = cfd_device_clock::now();
    pd->fresh = pd->moved = false;

    const long np = long(P.size()), ncol = long(p->knox)*p->knoy;
    const int nt = host_par_on() && np>=131072 ? 48 : 1;    // parts of the threads
    std::atomic<bool> bad{false};
    std::vector<int> &in = pd->in, &num = pd->num;
    in.resize(np);
    filled(num,size_t(nt*ncol),0);

    pd->at.resize(np);
    pd->idx.resize(np);
    pd->list.resize(np);
    pd->col.resize(ncol+1);
    pd->vc.resize(pd->nc);

    // the column and k of each particle and what the kernels get of it, the particles of each part in the columns. The
    // particles themselves are read here only: they are long, and the memory sets the time
    const bool single_dev = pd->dev->precision()!=2;
    pd->vol.resize(np);
    pd->pos.resize(single_dev ? 2*size_t(np) : 4*size_t(np));

    auto read = [&](auto *to)
    {
        typedef typename std::remove_pointer<decltype(to)>::type REAL;

        host_par(nt,[&](int t0, int t1)
        {
            for(int q=t0; q<t1; ++q)
            {
            int *h = &num[q*ncol];

            for(long n=np*q/nt; n<np*(q+1)/nt; ++n)
            {
                const pic_data &r = P[n];
                const int i = cellat(p,0,r.x), j = cellat(p,1,r.y), k = cellat(p,2,r.z);

                if(i<0 || i>=p->knox || j<0 || j>=p->knoy || k<0 || k>=p->knoz)
                {
                bad = true;
                break;
                }

                in[n] = i*p->knoy+j;
                pd->at[n] = k;
                ++h[in[n]];

                to[4*n] = REAL((r.x-p->XN[i+marge])/p->DXN[i+marge]);
                to[4*n+1] = REAL((r.y-p->YN[j+marge])/p->DYN[j+marge]);
                to[4*n+2] = REAL((r.z-p->ZN[k+marge])/p->DZN[k+marge]);
                to[4*n+3] = REAL(r.vol);
                pd->vol[n] = r.vol;
            }
            }
        });
    };

    if(single_dev)
    read(reinterpret_cast<float*>(pd->pos.data()));
    else
    read(pd->pos.data());

    // a particle beyond the grid: the host
    if(bad)
    return false;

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

        for(long n=np*q/nt; n<np*(q+1)/nt; ++n)
        pd->list[h[in[n]]++] = int(n);
        }
    });

    // the columns, in parts with about the same number of particles
    const int nq = nt>1 ? 4*nt : 1;
    host_par(nq,[&](int q0, int q1)
    {
        auto from = [&](int q) { return q>=nq ? int(ncol) : (q<=0 ? 0 : int(std::lower_bound(pd->col.begin(),pd->col.begin()+ncol,np*q/nq)-pd->col.begin())); };

        for(int q=q0; q<q1; ++q)
        if(pd->dev->precision()==2)
        dev_place<double>(p,from(q),from(q+1));
        else
        dev_place<float>(p,from(q),from(q+1));
    });

    pd->fresh = true;
    tick(pd->tbuild,t);
    ++pd->nbuild;
    return true;
}

// the water of the particles per cell (pic_f::phi_deep)
const std::vector<double>* pic_f::dev_water(lexer *p)
{
    return dev_use(p) && dev_build(p) ? &pd->vc : nullptr;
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
    H.ni=int(P.size());
    H.aX0=int(pd->oX); H.aED=int(pd->oC); H.aXI=int(pd->oV); H.aYO=int(pd->oD);
    H.aRF=int(pd->oS); H.aRX=int(pd->oO); H.aVI=int(pd->oR);
    H.aU=int(pd->oU[0]); H.aV=int(pd->oU[1]); H.aW=int(pd->oU[2]);
    H.aUC=int(pd->oW[0]); H.aVC=int(pd->oW[1]); H.aWC=int(pd->oW[2]);
    H.aPHI=int(pd->oPHI); H.aOUT=int(pd->oOUT);
    H.bFLAG=int(pd->bNEAR); H.bM=int(pd->bSKIP);
    H.aN0=int(pd->oN[0]); H.aN1=int(pd->oN[1]); H.aN2=int(pd->oN[2]);
    H.aP0=int(pd->oP[0]); H.aP1=int(pd->oP[1]); H.aP2=int(pd->oP[2]);
}

bool pic_f::dev_run(lexer *p, int kernel, const cfd_host_par &H)
{
    double t = cfd_device_clock::now();
    std::string err;
    pd->dev->launch(kernel,H);

    if(!pd->dev->sync(err))
    {
    std::cout<<"N 60 "<<p->N60<<": "<<err<<" - the particles run on the CPU"<<std::endl;
    pd->failed = true;
    return false;
    }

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

    double t = cfd_device_clock::now();

    dev_with(pd->oV,[&](auto *V)
    {
        typedef typename std::remove_pointer<decltype(V)>::type REAL;

        each([&](size_t s, size_t e)
        {
            for(size_t m=s; m<e; ++m)
            {
            const pic_data &q = P[pd->idx[m]];
            auto *v = V+12*m;
            v[0] = REAL(q.u);
            v[1] = REAL(q.v);
            v[2] = REAL(q.w);
            for(int b=0; b<9; ++b)
            v[3+b] = REAL(q.b[b]);
            }
        });
    });

    tick(pd->tsend,t);

    cfd_host_par H;
    dev_par(p,H);
    H.i0 = H.j0 = H.k0 = -1;
    H.ni = p->knox+2;
    H.nj = p->knoy+2;
    H.nk = p->knoz+2;
    H.q1 = 1.0e20;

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
            h[q+k] = in && k+p->kmin>=-1 && k+p->kmin<=p->knoz ? double(D[q+k]) : none[n];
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

    if(!dev_run(p,CFK_pmove,H))
    return false;

    t = cfd_device_clock::now();
    std::atomic<long> nh{0};

    dev_with(0,[&](auto *F)
    {
        const auto *V = F+pd->oV;
        const auto *D = F+pd->oD;

        each([&](size_t s, size_t e)
        {
            long h = 0;

            for(size_t m=s; m<e; ++m)
            {
            pic_data &q = P[pd->idx[m]];

            if(D[4*m+3]!=0)
            {
            g2p_one(p,a,q,dtv,far);
            ++h;
            continue;
            }

            const auto *v = V+12*m;
            q.u = double(v[0]);
            q.v = double(v[1]);
            q.w = double(v[2]);
            for(int b=0; b<9; ++b)
            q.b[b] = double(v[3+b]);
            }

            nh += h;
        });
    });

    pd->nhost += nh;
    pd->moved = true;
    tick(pd->tread,t);
    return true;
}

// the displacements of dev_g2p; gone: 1 for a particle that left the domain
bool pic_f::dev_move(lexer *p, fdm *a)
{
    if(pd==nullptr || !pd->moved || !pd->fresh || pd->idx.size()!=P.size())
    return false;

    double t = cfd_device_clock::now();

    dev_with(pd->oD,[&](auto *D)
    {
        each([&](size_t s, size_t e)
        {
            for(size_t m=s; m<e; ++m)
            {
            const int n = pd->idx[m];
            pic_data &q = P[n];
            gone[n] = 0;

            if(D[4*m+3]==0)
            {
            const double x = q.x+double(D[4*m]), y = q.y+double(D[4*m+1]), z = q.z+double(D[4*m+2]);

            if(x>xglo_s && x<xglo_e && y>yglo_s && y<yglo_e && z>zglo_s && z<zglo_e)
            {
            q.x = x;
            q.y = y;
            q.z = z;
            continue;
            }
            }

            gone[n] = move_one(p,a,q) ? 0 : 1;
            }
        });
    });

    dev_stale();
    tick(pd->tread,t);
    return true;
}

// the sums of the water fraction at the cells that are not deep in the water (pic_f::phi_band)
bool pic_f::dev_fraction(lexer *p, std::vector<double> &sw, int reach)
{
    if(!dev_use(p) || !dev_build(p))
    return false;

    double t = cfd_device_clock::now();
    unsigned char *skip = pd->dev->bytes()+pd->bSKIP;

    host_range(pd->nc,[&](long s, long e)
    {
    for(long l=s; l<e; ++l)
    skip[l] = (crad[l]<=0.0 || (!deep.empty() && deep[l])) ? 1 : 0;
    });
    tick(pd->tsend,t);

    cfd_host_par H;
    dev_par(p,H);
    H.n56 = reach;

    if(!dev_run(p,CFK_pfrac,H))
    return false;

    t = cfd_device_clock::now();
    pd->dev->get(pd->oOUT,sw.data(),pd->nc);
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

    if(!dev_run(p,CFK_pshift,H))
    return false;

    t = cfd_device_clock::now();

    dev_with(0,[&](auto *F)
    {
        const auto *V = F+pd->oV;
        const auto *D = F+pd->oD;

        each([&](size_t s, size_t e)
        {
            for(size_t m=s; m<e; ++m)
            {
            pic_data &q = P[pd->idx[m]];

            if(D[4*m+3]==0)
            {
            const double x = q.x+double(D[4*m]), y = q.y+double(D[4*m+1]), z = q.z+double(D[4*m+2]);

            if(x>xglo_s && x<xglo_e && y>yglo_s && y<yglo_e && z>zglo_s && z<zglo_e)
            {
            q.x = x;
            q.y = y;
            q.z = z;
            q.u += double(V[12*m]);
            q.v += double(V[12*m+1]);
            q.w += double(V[12*m+2]);
            continue;
            }
            }

            volume_move_one(p,a,q);
            }
        });
    });

    dev_stale();
    tick(pd->tread,t);
    return true;
}

// the sums of the repulsion of the neighbours (pic_f::redist_iter), f: three numbers per particle
bool pic_f::dev_pairs(lexer *p, std::vector<double> &f, int reach)
{
    if(!dev_use(p) || !dev_build(p))
    return false;

    double t = cfd_device_clock::now();

    dev_with(pd->oD,[&](auto *D)
    {
        each([&](size_t s, size_t e)
        {
        for(size_t m=s; m<e; ++m)
        D[4*m+3] = rmobile[pd->idx[m]] ? 1 : 0;
        });
    });
    tick(pd->tsend,t);

    cfd_host_par H;
    dev_par(p,H);
    H.n56 = reach;
    H.q0 = 1.0/(double(npd)*double(npd));

    if(!dev_run(p,CFK_ppair,H))
    return false;

    t = cfd_device_clock::now();

    dev_with(pd->oD,[&](auto *D)
    {
        each([&](size_t s, size_t e)
        {
        for(size_t m=s; m<e; ++m)
        for(int c=0; c<3; ++c)
        f[3*size_t(pd->idx[m])+c] = double(D[4*m+c]);
        });
    });
    tick(pd->tread,t);
    return true;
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
void pic_f::dev_say(const char *what, const std::vector<pic_data> &D, const std::vector<pic_data> &Q)
{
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

    pd->tbuild = pd->tsend = pd->tkern = pd->tread = 0.0;
    pd->nbuild = pd->nhost = 0;
}
