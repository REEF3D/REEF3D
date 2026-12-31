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


#include"komega_device.h"
#include"host_threads.h"
#include"cfd_share.h"
#include"komega_IM1.h"
#include"cfd_device_kernels.h"
#include"cfd_ghost_device.h"
#include"bc_noflux.h"
#include"lexer.h"
#include"idiff2_FS_device.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"field4.h"
#include"cfd_rowloop.h"
#include<climits>
#include<cstdlib>
#include<cstring>
#include<iostream>

komega_device *komega_device::holder = nullptr;

komega_device::komega_device(lexer *p) : weno_nug_func(p)
{
}

komega_device::~komega_device()
{
    if(holder==this)
    holder = nullptr;

    delete dev;
}

void komega_device::host()
{
    if(holder==nullptr || !holder->there || holder->failed)
    return;

    holder->dev->get_where(holder->oE0,holder->take[2].data(),holder->ncell,holder->mod->eddyv0.V);

    // k and omega of the last step (komega_IM1::ktimesave, etimesave)
    std::copy(holder->mod->kin.V,holder->mod->kin.V+holder->ncell,holder->mod->kn.V);
    std::copy(holder->mod->eps.V,holder->mod->eps.V+holder->ncell,holder->mod->en.V);

    holder->plan[0] = holder->plan[1] = 2;
}

void komega_device::eddy_inflow(lexer *p, fdm *a)
{
    long at = 0;
    komega_device *d = holder;

    if(d==nullptr || !d->there || d->failed || cfd_share_mode()==0)
    {
    cfd_share::drop(cfd_share::EDDY);
    return;
    }

    // inside the grid: sent as a whole by who reads it
    for(int n=0; n<p->gcin_count; ++n)
    if(p->gcin[n][0]!=0)
    {
    cfd_share::drop(cfd_share::EDDY);
    return;
    }

    if(d->slab.size()==0)
    for(int ii=p->imin; ii<4; ++ii)
    for(long q=long(ii-p->imin)*p->jmax*p->kmax; q<long(ii+1-p->imin)*p->jmax*p->kmax; ++q)
    d->slab.push_back(int(q));

    d->dev->put_list(d->oE,d->slab.data(),long(d->slab.size()),a->eddyv.V);
}

bool komega_device::use(lexer *p)
{
    if(p->N60<=0 || p->N40!=5 || !(p->T10==2 || p->T10==22) || p->j_dir==0)
    return false;

    // REEF3D_CFD_DEVICE_KOMEGA=0: the model of the host
    if(const char *e=getenv("REEF3D_CFD_DEVICE_KOMEGA"))
    if(e[0]=='0')
    return false;

    const char *why = nullptr;

    if(p->mpi_size>1)
    why = "more than one rank is";
    else if(p->T10!=2)
    why = "the URANS form T 10 22 is";
    else if(p->T12!=5 && p->T12!=55)
    why = "a convection of k and omega other than T 12 5 is";
    else if(p->T39!=0)
    why = "the option T 39 is";
    else if(p->D20!=2)
    why = "a diffusion other than D 20 2 is";
    else if(p->F41>0 || p->F81>0 || p->F80>0)
    why = "the single phase (F 41), the particles (F 81) and the volume of fluid (F 80) are";
    else if(p->periodic1==1 || p->periodic2==1 || p->periodic3==1)
    why = "periodic boundaries are";
    else if(p->S10>0 || p->B200>0 || p->toporead>0)
    why = "a sediment bed and a porous medium are";
    else if(p->X10>0 || p->Z10>0 || p->Z30>0 || p->Z40>0)
    why = "moving bodies and structures are";
    else if(p->G1>0)
    why = "the mesh refinement (G 1) is";

    if(why!=nullptr)
    {
        static bool said = false;
        if(!said && p->mpirank==0)
        cout<<"N 60: "<<why<<" not in the k-omega model of the device - the turbulence model runs on the CPU"<<endl;
        said = true;
        return false;
    }

    return true;
}

bool komega_device::stop(lexer *p, const std::string &err)
{
    if(p->mpirank==0)
    cout<<"N 60: "<<err<<" - the turbulence model runs on the CPU"<<endl;

    failed = true;
    return false;
}

// the device of the rank, the arrays, the spacings and the coefficients of the convection (weno_nug_func)
void komega_device::build(lexer *p, fdm *a, komega_IM1 *m)
{
    ncell = long(p->imax)*p->jmax*p->kmax;

    const int kno[3] = {p->knox, p->knoy, p->knoz};
    long len[3], lent[3];

    long o = 0;
    auto add = [&](long n){const long at=o; o+=n; return at;};

    oA[0] = add(ncell);
    oA[1] = add(ncell);
    oX = add(ncell);

    oE0 = add(ncell);
    oE = add(ncell);
    oU = add(ncell);
    oV = add(ncell);
    oW = add(ncell);
    oVI = add(ncell);

    if(p->T36>0)
    oPH = add(ncell);
    if(p->T36==2)
    oWD = add(ncell);
    oRO = p->T45>0 ? add(ncell) : 0;

    oRW = add(8*ncell);
    oOUT = add(ncell);
    oRS = add(long(p->knox)*p->knoy);
    oFC = add(long(p->imax)*p->jmax);
    oDP = add(long(p->imax)*p->jmax);

    for(int d=0; d<3; ++d)
    {
    len[d] = kno[d] + 2*marge;
    lent[d] = kno[d] + 8;        // the tables of weno_nug_func
    oDN[d] = add(len[d]);
    oDX[d] = add(len[d]);
    oQ[d] = add(12*lent[d]);
    oC[d] = add(6*lent[d]);
    oI[d] = add(18*lent[d]);
    }

    // the lists behind the four bytes of the cells
    long nb = 4*ncell;

    capg = p->gcb4_count + 64;
    capw = p->gcb4_count + p->gcdf4_count + 64;
    capc = 2*long(p->gcdf4_count) + 64;

    for(int m=0; m<4; ++m)
    {
    bG[m] = nb; nb += 6*capg;
    oG[m] = add(long(cfd_ghost_map::TYPE)*cfd_ghost_map::TMAX);
    }

    bC = nb; nb += 8*capc;
    bW = nb; nb += 4*capw;
    oWL = add(3*capw);

    std::string err;

    if(o>=long(INT_MAX) || nb>=long(INT_MAX))
    err = "the grid of the rank is too large for the offsets of the kernels";
    else
    dev = cfd_device::shared(p->N60,err);

    if(dev==nullptr)
    {
    stop(p,err);
    return;
    }

    dev->build(o,nb);

    double *DN[3] = {p->DXN, p->DYN, p->DZN};
    double *DP[3] = {p->DXP, p->DYP, p->DZP};
    double ****QF[3] = {qfx, qfy, qfz};
    double ***CF[3] = {cfx, cfy, cfz};
    double ****IS[3] = {isfx, isfy, isfz};

    for(int d=0; d<3; ++d)
    {
        std::vector<double> q(size_t(12*lent[d]),0.0), c(size_t(6*lent[d]),0.0), is(size_t(18*lent[d]),0.0);

        for(long n=0; n<lent[d]; ++n)
        for(int r=0; r<6; ++r)
        {
            c[size_t(6*n+r)] = CF[d][n][0][r];

            for(int l=0; l<2; ++l)
            q[size_t(12*n+2*r+l)] = QF[d][n][0][r][l];

            for(int l=0; l<3; ++l)
            is[size_t(18*n+3*r+l)] = IS[d][n][0][r][l];
        }

        dev->put(oDN[d],DN[d],len[d]);
        dev->put(oDX[d],DP[d],len[d]);
        dev->put(oQ[d],q.data(),12*lent[d]);
        dev->put(oC[d],c.data(),6*lent[d]);
        dev->put(oI[d],is.data(),18*lent[d]);
    }

    made = true;
}

// the wall laws (komega_bc::wall_law_kin, wall_law_omega) as three numbers per cell: k gets sqrt(k) A on the
// diagonal and |u|^3 B on the right, omega becomes sqrt(k) C, the mean of its walls
bool komega_device::walls(lexer *p, fdm *a, ghostcell *pgc, komega_IM1 *m)
{
    const long si = long(p->jmax)*p->kmax, sj = p->kmax;
    const double kap = 0.4;

    // the rows of the host are numbered as the cells of LOOP
    std::vector<int> cell;
    LOOP
    cell.push_back(int(IJK));

    std::vector<double> A(size_t(ncell),0.0), B(A), C(A), N(A);
    unsigned char *b1 = dev->bytes() + ncell;

    const int nb = p->gcb4_count, nd = p->gcdf4_count;

    for(int l=0; l<nb+nd; ++l)
    {
        const int *g = (l<nb) ? p->gcb4[l] : p->gcdf4[l-nb];
        const int cs = g[3], bc = g[4];
        const bool wall = l>=nb || bc==5 || bc==21 || bc==22 || bc==41 || bc==42 || bc==43;

        if((!wall && !(bc==3 && cs==6)) || (l<nb && bc_periodic_face(p,g[0],g[1],g[2],cs)))
        continue;

        const long q = (long(g[0])-p->imin)*si + (long(g[1])-p->jmin)*sj + g[2]-p->kmin;
        double y = 0.5*((cs==1 || cs==4) ? p->DXN[g[0]+marge] : ((cs==2 || cs==3) ? p->DYN[g[1]+marge] : p->DZN[g[2]+marge]));
        const double ks = m->ks_val(p,a,g[0],g[1],g[2],cs,bc);

        if(30.0*y<ks)
        y = ks/30.0;

        const double up = (1.0/kap)*MAX(1.0,log(30.0*(y/ks)));

        if(wall)
        {
        A[size_t(q)] += pow(p->cmu,0.75)*up/y;
        B[size_t(q)] += 1.0/(up*up*y);
        b1[q] |= 1;
        }

        C[size_t(q)] += 1.0/(kap*y*pow(p->cmu,0.25));
        N[size_t(q)] += 1.0;
    }

    // against the host: random velocities and k, the rows of both equations
    {
        field4 x(p), y(p), z(p), kk(p);
        unsigned long long r = 88172645463325252ull;
        auto rnd = [&](){r ^= r<<13; r ^= r>>7; r ^= r<<17; return double(r>>12)/4503599627370496.0;};

        for(long n=0; n<ncell; ++n)
        {
        x.V[n] = rnd()-0.5; y.V[n] = rnd()-0.5; z.V[n] = rnd()-0.5; kk.V[n] = rnd();
        }

        std::swap(a->u.V,x.V); std::swap(a->v.V,y.V); std::swap(a->w.V,z.V);

        bool same = true;

        for(int e=0; e<2; ++e)
        {
            for(size_t n=0; n<cell.size(); ++n)
            a->M.p[n] = a->rhsvec.V[n] = 0.0;

            m->bckomega_start(a,p,kk,m->eps,e==0 ? 20 : 30);

            for(size_t n=0; n<cell.size() && same; ++n)
            {
                const size_t q = size_t(cell[n]);
                const double u = 0.5*(a->u.V[q]+a->u.V[q-si]), v = 0.5*(a->v.V[q]+a->v.V[q-sj]), w = 0.5*(a->w.V[q]+a->w.V[q-1]);
                const double s = sqrt(u*u + v*v + w*w), sk = sqrt(kk.V[q]);
                const double pd = (e==0) ? sk*A[q] : (N[q]>0.5 ? 1.0e20*N[q] : 0.0);
                const double rd = (e==0) ? s*s*s*B[q] : 1.0e20*sk*C[q];

                same = fabs(a->M.p[n]-pd)<=1.0e-10*fabs(pd) && fabs(a->rhsvec.V[n]-rd)<=1.0e-10*fabs(rd);
            }
        }

        std::swap(a->u.V,x.V); std::swap(a->v.V,y.V); std::swap(a->w.V,z.V);

        if(!same)
        return false;
    }

    std::vector<double> t;
    unsigned char *w = dev->bytes() + bW;
    nW = 0;

    for(const int q : cell)
    if(N[size_t(q)]>0.5 && p->flagsf4[q]>=0)
    {
        if(nW>=capw)
        return false;

        for(int r=0; r<4; ++r)
        w[4*nW+r] = (unsigned char)((q>>(8*r))&255);

        t.push_back(A[size_t(q)]);
        t.push_back(B[size_t(q)]);
        t.push_back(C[size_t(q)]/N[size_t(q)]);
        ++nW;
    }

    if(nW>0)
    dev->put(oWL,t.data(),3*nW);

    return true;
}

// what follows from the flags of the grid: the bytes of the cells and the lists. false: not a map of the kernels
bool komega_device::lists(lexer *p, fdm *a, ghostcell *pgc, ioflow *pflow, komega_IM1 *m)
{
    if(long(kflag.size())==ncell && kcount[0]==p->gcb4_count && kcount[1]==p->gcdf4_count && kcount[2]==p->gcin_count
       && cfd_flags_same(kflag,p->flag4,size_t(ncell),kgen,false) && cfd_flags_same(ksolid,p->flagsf4,size_t(ncell),kgen))
    return true;

    if(p->gcb4_count+64>capg || p->gcin_count+64>capg || p->gcb4_count+p->gcdf4_count+64>capw || 2*long(p->gcdf4_count)+64>capc)
    return false;

    kflag.assign(p->flag4,p->flag4+ncell);
    ksolid.assign(p->flagsf4,p->flagsf4+ncell);
    kcount[0] = p->gcb4_count;
    kcount[1] = p->gcdf4_count;
    kcount[2] = p->gcin_count;

    const long si = long(p->jmax)*p->kmax, sj = p->kmax;
    const long st[6] = {-si,si,-sj,sj,-1,1};

    std::string err;
    if(!dev->sync(err))
    return false;

    unsigned char *b = dev->bytes();
    memset(b,0,size_t(4*ncell));

    for(long n=0; n<ncell; ++n)
    if(p->flagsf4[n]>0)
    b[ncell+n] = 2;

    // the cross derivatives of gradient_momscalar_generic: no velocity on one of the two sides of the cell
    auto side = [&](const int *fl, long q, long c, long d)
    {
        int s = 0;

        if(fl[q]<0 && fl[q-d]<0 && fl[q+d]<0)
        s = 1;

        if(fl[q-c]<0 && fl[q-c-d]<0 && fl[q-c+d]<0)
        s = 2;

        return s;
    };

    LOOP
    {
        const long q = IJK;
        int c = 128;

        if(p->flagsf4[q]<0)
        c += 64;

        for(int d=0; d<6; ++d)
        if(p->flag4[q+st[d]]<0 || (p->flagsf4[q]>0 && p->flagsf4[q+st[d]]<0))
        c += 1<<d;

        // a discharge inflow: k and omega beyond the face as given (komega_bc::bc_matrix)
        if(c%2==1 && p->IO[Im1JK]==1 && p->B60>=1)
        b[ncell+q] |= 4;

        b[q] = (unsigned char)(c);
        b[2*ncell+q] = (unsigned char)(side(p->flag1,q,si,sj) + 4*side(p->flag2,q,sj,si) + 16*side(p->flag1,q,si,1) + 64*side(p->flag3,q,1,si));
        b[3*ncell+q] = (unsigned char)(side(p->flag2,q,sj,1) + 4*side(p->flag3,q,1,sj));
    }

    big[0] = -1.0;
    cells.assign(size_t(ncell),0);
    LOOP
    cells[size_t(IJK)] = 1;

    // the ghost cells
    const int gcv[3] = {20,30,24};

    for(int l=0; l<3; ++l)
    {
        cfd_ghost_map M;

        if(!M.build(p,pgc,3,gcv[l]) || M.n>capg)
        return false;

        nG[l] = M.n;

        if(M.n>0)
        {
        memcpy(b+bG[l],M.item.data(),M.item.size());
        dev->put(oG[l],M.table.data(),long(M.table.size()));
        }

        take[l].assign(size_t(ncell),0);
        LOOP
        take[l][size_t(IJK)] = 1;
        for(const int q : M.set)
        take[l][size_t(q)] = 1;
    }

    // the inflow: no gradient in the three ghost cells (rans_io::inflow_turb with B 60 0)
    {
        std::vector<double> t(size_t(cfd_ghost_map::TYPE),0.0);
        t[0] = double(-si);
        t[1] = 7.0;
        t[2] = t[5] = t[8] = 1.0;
        dev->put(oG[3],t.data(),long(t.size()));

        nG[3] = p->gcin_count;
        inq.clear();
        inc.clear();

        for(int n=0; n<p->gcin_count; ++n)
        {
            i = p->gcin[n][0];
            j = p->gcin[n][1];
            k = p->gcin[n][2];

            const long q = IJK;

            for(int r=0; r<4; ++r)
            b[bG[3]+6*n+r] = (unsigned char)((q>>(8*r))&255);

            b[bG[3]+6*n+4] = b[bG[3]+6*n+5] = 0;

            for(long g=1; g<=3; ++g)
            {
            take[0][size_t(q-g*si)] = take[1][size_t(q-g*si)] = 1;
            inq.push_back(int(q-g*si));
            }

            for(long g=0; g<=3 && i+g<p->knox; ++g)
            inc.push_back(int(q+g*si));
        }
    }

    // the values the solids take: solid_forcing_lsm on the numbers of the cells
    {
        field4 x(p);
        for(long n=0; n<ncell; ++n)
        x.V[n] = double(n);

        pgc->solid_forcing_lsm(p,a,x);

        std::vector<unsigned char> set(size_t(ncell),0);
        std::vector<long> src;
        nC = 0;

        for(long n=0; n<ncell; ++n)
        if(x.V[n]!=double(n))
        {
            const long s = long(x.V[n]);

            if(x.V[n]!=double(s) || s<0 || s>=ncell || nC>=capc)
            return false;

            for(int r=0; r<4; ++r)
            {
            b[bC+8*nC+r] = (unsigned char)((n>>(8*r))&255);
            b[bC+8*nC+4+r] = (unsigned char)((s>>(8*r))&255);
            }

            set[size_t(n)] = 1;
            src.push_back(s);
            take[0][size_t(n)] = take[1][size_t(n)] = 1;
            ++nC;
        }

        for(const long s : src)
        if(set[size_t(s)])
        return false;
    }

    // the factor of the zone of the wave generation, one per column
    {
        field4 x(p);
        std::fill(x.V,x.V+ncell,1.0);

        const double t = p->wavecalctime;
        pflow->turb_relax(p,a,pgc,x);
        p->wavecalctime = t;

        std::vector<double> f(size_t(p->imax)*p->jmax,1.0);
        std::vector<char> known(f.size(),0);

        LOOP
        {
            const size_t c = size_t(i-p->imin)*p->jmax + size_t(j-p->jmin);

            if(known[c] && f[c]!=x(i,j,k))
            return false;

            f[c] = x(i,j,k);
            known[c] = 1;
        }

        dev->put(oFC,f.data(),long(f.size()));
    }

    return walls(p,a,pgc,m);
}

void komega_device::par(lexer *p, cfd_host_par &H) const
{
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.jdir=p->j_dir; H.mg=marge; H.ipol=4;
    H.aU=int(lU); H.aV=int(lV); H.aW=int(lW); H.aVI=int(lVI); H.aED=int(oE0); H.aPG=int(oE);
    H.aRF=int(oRW); H.aOUT=int(oOUT); H.aX0=int(oWL); H.aPHI=int(oPH);
    H.aN0=int(oDN[0]); H.aN1=int(oDN[1]); H.aN2=int(oDN[2]);
    H.aP0=int(oDX[0]); H.aP1=int(oDX[1]); H.aP2=int(oDX[2]);
    H.aQX=int(oQ[0]); H.aQY=int(oQ[1]); H.aQZ=int(oQ[2]);
    H.aCX=int(oC[0]); H.aCY=int(oC[1]); H.aCZ=int(oC[2]);
    H.aIX=int(oI[0]); H.aIY=int(oI[1]); H.aIZ=int(oI[2]);
    H.wpsi=psi;
    H.weps=weno_nug_func::epsilon;
    H.pi=PI;
    H.rdt=1.0/p->dt;
}

void komega_device::ghosts(lexer *p, int m, long at)
{
    if(nG[m]<=0)
    return;

    cfd_host_par H;
    par(p,H);
    H.ni=int(nG[m]);
    H.aU=int(at);
    H.aX0=int(oG[m]);
    H.bM=int(bG[m]);
    dev->launch(CFK_gface,H);
}

void komega_device::copies(lexer *p, long at)
{
    if(nC<=0)
    return;

    cfd_host_par H;
    par(p,H);
    H.ni=int(nC);
    H.aU=int(at);
    H.bM=int(bC);
    dev->launch(CFK_kcopy,H);
}

// Jacobi sweeps on the field at x until the change of a sweep is small against the values (the mean over the cells);
// as many in one queue as the step before took. In pairs, there and back, so that the field stays where it is with
// the ghost cells no routine of the host sets (those of omega at the wave generation)
bool komega_device::sweeps(lexer *p, cfd_host_par H, int eq, double small, long x)
{
    const double tol = dev->precision()==2 ? 1.0e-13 : 1.0e-6;
    const double cells = double(p->knox)*p->knoy*p->knoz;
    int n = MAX(plan[eq],1), done = 0;     // pairs
    double last = 1.0e30;

    H.q0 = small;

    while(done<PLAN)
    {
        for(int s=0; s<2*n; ++s)
        {
            H.aXI=int(s%2==0 ? x : oX);
            H.aYO=int(s%2==0 ? oX : x);
            dev->launch(CFK_kjac,H);
        }

        done += n;

        cfd_host_par S = H;
        S.aF=int(oRS);
        dev->launch(CFK_rsum,S);

        std::string err;
        if(!dev->sync(err))
        return stop(p,err);

        const double r = sqrt(dev->sum(oRS,long(p->knox)*p->knoy)/cells);

        if(!(r<1.0e30))
        return stop(p,"the sweeps of the turbulence model gave no number");

        if(r<=tol)
        {
        // one pair less in the next step if there is room
        plan[eq] = (r<0.05*tol && done>1) ? done-1 : done;
        return true;
        }

        // (round-off: the sweeps gain no more)
        if(done>4 && r<20.0*tol && r>0.7*last)
        {
        plan[eq] = done-n;
        return true;
        }

        last = r;
        n = done<8 ? 1 : 2;
    }

    return stop(p,"the sweeps of the turbulence model do not converge");
}

bool komega_device::start(lexer *p, fdm *a, ghostcell *pgc, ioflow *pflow, komega_IM1 *m)
{
    if(failed)
    return false;

    if(!made)
    {
        build(p,a,m);

        if(failed)
        return false;
    }

    const bool tm = cfd_device_clock::on();
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](double &acc){if(tm){const double t=cfd_device_clock::now(); acc+=t-t0; t0=t;}};

    if(!lists(p,a,pgc,pflow,m))
    return stop(p,"the boundaries of k and omega are not a map of the cells next to them, or the wall laws are not those of the kernel");

    // the first step: the fields of the host
    if(!there)
    {
        dev->put(oA[0],m->kin.V,ncell);
        dev->put(oA[1],m->eps.V,ncell);
        dev->put(oE0,m->eddyv0.V,ncell);
        dev->put(oE,a->eddyv.V,ncell);

        // the distance to the wall is that of the start of the run (driver::driver_ini_cfd)
        if(p->T36==2)
        dev->put(oWD,a->walld.V,ncell);

        big[0] = big[1] = -1.0;

        mod = m;
        holder = this;
        there = true;
    }

    // values below a millionth of the largest count as this much in the test of the sweeps. The largest was found when
    // the result of the last step was read; from the host in the first step and where the cells have changed
    if(big[0]<0.0 || cfd_share_mode()!=1)
    {
    const cfd_rows R4(p,3);
    const double *kv=m->kin.V, *wv=m->eps.V;
    const double hk = R4.largest(0.0,[&](long q, int kk){return kv[q+kk];});
    const double hw = R4.largest(0.0,[&](long q, int kk){return wv[q+kk];});

    if(cfd_share_mode()==2 && big[0]>=0.0 && (big[0]!=hk || big[1]!=hw))
    cfd_share_complain("the largest k and omega");

    big[0] = hk;
    big[1] = hw;
    }

    const double small[2] = {MAX(1.0e-6*big[0],1.0e-14),MAX(1.0e-6*big[1],1.0e-10)};

    if(cfd_share_mode()==2 && p->T36==2)
    cfd_share::compare("distance to the wall",a->walld.V,dev->root(),dev->view_base()+oWD,ncell,p->count);

    // the velocities where the projection left them on the device, the viscosity where the diffusion has it
    long at[3] = {0,0,0};

    if(cfd_share_mode()>0 && dev->root()!=dev && idiff2_FS_device::mirror(p,a->u.V,a->v.V,a->w.V,dev->root(),at,p->count-1))
    {
    const long b = dev->view_base();
    lU = at[0]-b; lV = at[1]-b; lW = at[2]-b;
    }

    else
    {
    dev->put(oU,a->u.V,ncell);
    dev->put(oV,a->v.V,ncell);
    dev->put(oW,a->w.V,ncell);
    lU = oU; lV = oV; lW = oW;
    }

    if(!cfd_share::take(cfd_share::VISC,a->visc.V,dev,ncell,p->count,lVI))
    {
    dev->put(oVI,a->visc.V,ncell);
    cfd_share::give(cfd_share::VISC,a->visc.V,dev,oVI);
    lVI = oVI;
    }

    if(p->T45>0)
    dev->put(oRO,a->ro.V,ncell);

    if(p->T36>0)
    dev->put(oPH,a->phi.V,ncell);

    // the level of the free surface is that of epsfsf
    pflow->waterlevel_update(p,a,pgc);

    if(p->T36==3)
    {
        std::vector<double> h(size_t(p->imax)*p->jmax,0.0);

        ILOOP
        JLOOP
        {
        k = 0;
        h[size_t(i-p->imin)*p->jmax + size_t(j-p->jmin)] = m->fsf_depth(p,a);
        }

        dev->put(oDP,h.data(),long(h.size()));
    }

    // the ghost cells at the inflow: the profile of the discharge inflow from the host (B 60), or no gradient
    if(p->B60>0)
    {
        m->inflow_turb(p,a,pgc);

        if(inq.size()>0)
        {
        dev->put_list(oA[0],inq.data(),long(inq.size()),m->kin.V);
        dev->put_list(oA[1],inq.data(),long(inq.size()),m->eps.V);

        // ioflow_f::inflow has limited the eddy viscosity in the air of the first four columns
        dev->put_list(oE,inc.data(),long(inc.size()),a->eddyv.V);
        }
    }
    else
    {
    ghosts(p,3,oA[0]);
    ghosts(p,3,oA[1]);
    }

    lap(clock.put);

    cfd_host_par H;
    par(p,H);

    // k, omega
    for(int eq=0; eq<2; ++eq)
    {
        H.first=eq;
        H.aF=int(oA[eq]);
        H.aRK=int(oA[1]);
        H.q0=1.0/(eq==0 ? m->kw_sigma_k : m->kw_sigma_w);
        H.q1=(eq==0) ? p->cmu : m->kw_beta;
        H.q2=(eq==0) ? 1.0 : m->kw_alpha;

        // the buoyancy term in the equation of k (T 45)
        H.pgr=(eq==0 && p->T45>0) ? p->T45 : 0;
        H.aPGR=int(oRO);
        H.q4=p->W20/0.85; H.gacc=p->W21/0.85; H.q3=p->W22/0.85;
        H.bk=1.0e-10;
        dev->launch(CFK_krow,H);
        H.pgr=0;

        if(nW>0)
        {
        cfd_host_par W = H;
        W.ni=int(nW);
        W.aF=int(oA[0]);
        W.bM=int(bW);
        dev->launch(CFK_kwall,W);
        }

        if(!sweeps(p,H,eq,small[eq],oA[eq]))
        return false;

        if(eq==0 && p->T45>0)
        {
        cfd_host_par D;
        par(p,D);
        D.first=9;
        D.aF=int(oA[0]);
        dev->launch(CFK_kdamp,D);
        }

        if(eq==1 && p->T36>0)
        {
        cfd_host_par D;
        par(p,D);
        D.first=p->T36;
        D.aF=int(oA[0]);
        D.aXI=int(oA[1]);
        D.aRK=int(oWD);
        D.aPG=int(oDP);
        D.q0=p->T38*(1.0/3.0);
        D.q1=p->T37;
        D.q2=2.5*pow(p->cmu,-0.25);
        dev->launch(CFK_kdamp,D);
        }

        ghosts(p,eq,oA[eq]);
        copies(p,oA[eq]);
    }

    // the eddy viscosity
    par(p,H);
    H.first=p->T34==1 ? 1 : 0;
    H.aF=int(oA[0]);
    H.aRK=int(oA[1]);
    H.aYO=int(oE);
    H.aPG=int(oFC);
    H.q0=p->T31;
    H.q1=0.0001;
    H.q2=p->T41>0 ? p->cmu*m->kw_alpha/(p->T42*m->kw_beta) : 0.0;
    dev->launch(CFK_kedv,H);
    ghosts(p,2,oE0);
    ghosts(p,2,oE);

    std::string err;
    if(!dev->sync(err))
    return stop(p,err);

    lap(clock.run);

    dev->get_where(oA[0],take[0].data(),ncell,m->kin.V);
    dev->get_where(oA[1],take[1].data(),ncell,m->eps.V);
    dev->get_where(oE,take[2].data(),ncell,a->eddyv.V);

    for(int eq=0; eq<2; ++eq)
    big[eq] = dev->largest_where(oA[eq],cells.data(),ncell);

    // the edges between two sides, from the ghost cells (ghostcell::start4)
    if(p->Y40==1 || p->Y40==3)
    {
    pgc->dgcpol(p,m->kin,p->dgc4,p->dgc4_count);
    pgc->dgcpol(p,m->eps,p->dgc4,p->dgc4_count);
    pgc->dgcpol(p,a->eddyv,p->dgc4,p->dgc4_count);
    }

    // the eddy viscosity for the diffusion, with those edges
    if(cfd_share_mode()>0)
    {
        if(edge.size()==0)
        {
        long q = 0;
        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
        for(int kk=p->kmin; kk<p->kmin+p->kmax; ++kk, ++q)
        if((ii<0 || ii>=p->knox) + (jj<0 || jj>=p->knoy) + (kk<0 || kk>=p->knoz) > 1)
        edge.push_back(int(q));
        }

    dev->put_list(oE,edge.data(),long(edge.size()),a->eddyv.V);
    cfd_share::give(cfd_share::EDDY,a->eddyv.V,dev,oE);
    }

    lap(clock.get);
    clock.step(p,"turbulence model",dev);

    p->kiniter = 2*plan[0];
    p->epsiter = 2*plan[1];

    static bool said = false;
    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the k-omega model on the device: "<<dev->name()<<" - k, omega and the eddy viscosity resident, "<<nW
        <<" cells with a wall law, Jacobi sweeps"<<endl;
    said = true;

    return true;
}
