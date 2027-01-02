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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"6DOF_reini_device.h"
#include"cfd_device.h"
#include"cfd_device_kernels.h"
#include"host_threads.h"
#include"lexer.h"
#include"reinidisc_f.h"
#include<cstdlib>
#include<string>

namespace
{
const int tw = 44;      // the numbers of a row of the tables (cfk_breini)

// f(a,b) for the parts of 0 .. n-1 in threads from n >= 4096 on
template<class F> void parts(long n, F &&f)
{
    const long grain = 1024;

    if(host_par_on() && n>=4096)
    host_par(MAX(int((n+grain-1)/grain),32),[&](int q0, int q1){if(q0*grain<n) f(q0*grain,MIN(n,q1*grain));});
    else
    f(0,n);
}
}

sixdof_reini_device::~sixdof_reini_device()
{
    delete dev;
}

bool sixdof_reini_device::start(lexer *p, const reinidisc_f *prd)
{
    if(state!=0)
    return state>0;

    state = -1;

    const char *e = getenv("REEF3D_CFD_DEVICE_REINI");

    if(p->N60<=0 || p->mpi_size>1 || prd->wtype!=0 || (e!=nullptr && e[0]=='0'))
    return false;

    std::string err;
    dev = cfd_device::shared(p->N60,err);

    if(dev==nullptr)
    return false;

    // the rows of the cells in the three directions
    const int n[3] = {p->knox,p->knoy,p->knoz};
    double ****qf[3] = {prd->qfx,prd->qfy,prd->qfz};
    double ***cf[3] = {prd->cfx,prd->cfy,prd->cfz};
    double ****isf[3] = {prd->isfx,prd->isfy,prd->isfz};
    const double *DP[3] = {p->DXP,p->DYP,p->DZP}, *DN[3] = {p->DXN,p->DYN,p->DZN};

    tab[0] = 0;
    tab[1] = long(n[0])*tw;
    tab[2] = tab[1] + long(n[1])*tw;
    T.assign(size_t(tab[2] + long(n[2])*tw),0.0);

    for(int d=0; d<3; ++d)
    if(d!=1 || p->j_dir==1)
    for(int c=0; c<n[d]; ++c)
    {
        double *t = &T[size_t(tab[d] + long(c)*tw)];
        const int m = c + increment::marge;

        for(int r=0; r<6; ++r)
        {
            t[2*r]   = qf[d][m][0][r][0];
            t[2*r+1] = qf[d][m][0][r][1];
            t[12+r]  = cf[d][m][0][r];

            for(int s=0; s<3; ++s)
            t[18+3*r+s] = isf[d][m][0][r][s];

            t[36+r] = 1.0/DP[d][m-3+r];
        }

        t[42] = DN[d][m];
        t[43] = DP[d][m];
    }

    state = 1;

    return true;
}

bool sixdof_reini_device::run(lexer *p, const reinidisc_f *prd, double *fb, const int *box, const std::vector<int> &cell, int steps)
{
    if(!start(p,prd))
    return false;

    const long nc = long(cell.size());

    if(nc==0)
    return true;

    // the box with the cells around it that the stencil reads
    const int kn[3] = {p->knox,p->knoy,p->knoz};
    int b[6];

    for(int d=0; d<3; ++d)
    {
        b[2*d]   = MAX(box[2*d]-3,0);
        b[2*d+1] = MIN(box[2*d+1]+3,kn[d]);
    }

    const int nx = b[1]-b[0], ny = b[3]-b[2], nz = b[5]-b[4];
    const int si = ny*nz, sj = nz;
    const long nb = long(nx)*si;
    const int fj = p->kmax, fi = p->jmax*p->kmax;

    // (two more blocks at the end of those of the device: room for a body that turns)
    if(nb>capn || nc>capl)
    {
        capn = MAX(capn,nb+nb/2);
        capl = MAX(capl,nc+nc/2);
        f0 = long(T.size());
        f1 = f0 + capn;
        dev->build(f1+capn,4*capl);
        dev->put(0,T.data(),long(T.size()));
    }

    // what ran before: done (the numbers and bytes are the host's until the next launch)
    std::string err;
    void *v = dev->sync(err) ? dev->root()->numbers() : nullptr;

    if(v==nullptr)
    {
    state = -1;
    return false;
    }

    const bool single = dev->precision()==1;
    float  *F = static_cast<float*>(v) + (single ? dev->view_base() : 0);
    double *D = static_cast<double*>(v) + (single ? 0 : dev->view_base());

    parts(nb,[&](long m0, long m1)
    {
        for(long m=m0; m<m1; ++m)
        {
            const int i = int(m/si), j = int((m/sj)%ny), k = int(m%sj);
            const double x = fb[(i+b[0]-p->imin)*fi + (j+b[2]-p->jmin)*fj + k+b[4]-p->kmin];

            if(single)
            F[f0+m] = F[f1+m] = float(x);
            else
            D[f0+m] = D[f1+m] = x;
        }
    });

    num.resize(size_t(nc));
    was.resize(size_t(nc));
    unsigned char *B = dev->bytes();

    parts(nc,[&](long m0, long m1)
    {
        for(long m=m0; m<m1; ++m)
        {
            const int q = cell[size_t(m)];
            const int l = (q/fi+p->imin-b[0])*si + ((q/fj)%p->jmax+p->jmin-b[2])*sj + q%fj+p->kmin-b[4];

            num[size_t(m)] = l;
            was[size_t(m)] = float(fb[q]);

            for(int r=0; r<4; ++r)
            B[4*m+r] = (unsigned char)((l>>(8*r))&255);
        }
    });

    cfd_host_par H;
    H.pi = PI;
    H.knox = nx;  H.knoy = ny;  H.knoz = nz;
    H.si = si;  H.sj = sj;
    H.jdir = p->j_dir;
    H.ni = int(nc);
    H.aTX = int(tab[0] + long(b[0])*tw);
    H.aTY = int(tab[1] + long(b[2])*tw);
    H.aTZ = int(tab[2] + long(b[4])*tw);
    H.q1 = prd->tie_slope();
    H.q2 = prd->psi;
    H.q4 = 1.0e-8;

    for(int it=0; it<steps; ++it)
    {
        // f1 = f0 + dt L(f0)
        H.aU = H.aV = int(f0);
        H.aW = int(f1);
        H.ak = 1.0;  H.bk = 0.0;
        H.q0 = p->F43;
        dev->launch(CFK_breini,H);

        // f0 = 1/2 f0 + 1/2 f1 + 1/2 dt L(f1)
        H.aU = int(f1);
        H.aV = H.aW = int(f0);
        H.ak = 0.5;  H.bk = 0.5;
        H.q0 = 0.5*p->F43;
        dev->launch(CFK_breini,H);
    }

    if(!dev->sync(err))
    {
    state = -1;
    return false;
    }

    parts(nc,[&](long m0, long m1)
    {
        for(long m=m0; m<m1; ++m)
        {
            const long l = f0 + num[size_t(m)];

            if(single)
            fb[cell[size_t(m)]] += double(F[l]) - double(was[size_t(m)]);
            else
            fb[cell[size_t(m)]] = D[l];
        }
    });

    return true;
}
