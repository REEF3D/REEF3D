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

#include"nhflow_device.h"
//  The non-hydrostatic pressure in the semi-implicit step (A 510 12/13 with A 520 > 0) on a device (N 60), one Cartesian
//  grid: nhflow_momentum_SI::nh_solve with the kernels of nhflow_device_kernels_nh.h.  The last pass of the step
//  (si_pass) solves the coupled system of the free surface and the pressure instead of the eta system.
//
//  The system is solved for the correction of the start (eta^n and the pressure, extrapolated in time) with the residual
//  of the full step as the right-hand side: single precision then holds the digits of the small changes.  FGMRES with one
//  V-cycle of the column multigrid as the CPU, the stopping test of the CPU (A 506: the largest residual of a row, in
//  metres, relative to that of the start), checked on the true residual at the end of a cycle.  The coarse
//  levels and the inverses of the diagonal blocks are kept for up to four steps (the rules of nh_solve_mg).
//  The host reads the scalars of every iteration from the shared memory: one wait per iteration.

#include"nhflow_device.h"
#include"nhflow_device_kernels.h"
#include"nhflow_momentum_SI.h"
#include"si_eta2D.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"host_threads.h"
#include"sflow_curv.h"
#include<cmath>
#include<atomic>
#include<chrono>
#include<algorithm>

namespace
{
    double nh_now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }

    long nh_up(long n)          // the start of an array of the solver: multiples of 64 numbers
    {
        return (n+63)/64*64;
    }
}

// the levels of the multigrid (nhflow_si_nhmg::setup: both directions, only the closer one for stretched columns) and the
// places of their arrays in NA_CMG; the length of NA_CMG
long nhflow_device::nh_levels(lexer *p)
{
    const long KB = p->knoz+1;
    double hx=0.0, hy=0.0;

    if(p->geo_curv==1)
    {
        // the mean normal distances of the columns (nhflow_momentum_SI::nh_spacing)
        int i,j;
        SLICELOOP4
        {
        hx += sflow_curv::dnorm(p,1,i,j)/(double(p->knox)*p->knoy);
        hy += sflow_curv::dnorm(p,2,i,j)/(double(p->knox)*p->knoy);
        }

        if(!std::isfinite(hx) || !std::isfinite(hy) || hx<=0.0 || hy<=0.0)
        hx = hy = 1.0;
    }

    else
    {
    for(int q=0; q<p->knox; ++q)
    hx += p->DXN[q+p->marge]/double(p->knox);

    for(int q=0; q<p->knoy; ++q)
    hy += p->DYN[q+p->marge]/double(p->knoy);
    }

    cl.clear();
    int ax = p->knox, ay = p->knoy;
    long o = 0;

    while(true)
    {
        nh_level l;
        l.nx = ax;
        l.ny = ay;
        const bool more = ax>2 || ay>2;
        const bool cx = ax>1 && (ay==1 || hx<1.5*hy), cy = ay>1 && (ax==1 || hy<1.5*hx);

        if(more)
        {
        l.rx = cx ? 2 : 1;
        l.ry = cy ? 2 : 1;
        }

        const long n = long(ax)*ay, v = long(ax+2)*(ay+2)*KB;
        l.D = o; o += nh_up(n*KB*KB);
        l.O = o; o += nh_up(n*4*(4*KB-4));
        l.V = o; o += nh_up(n*KB*KB);
        l.b = o; o += nh_up(v);
        l.x = o; o += nh_up(v);
        cl.push_back(l);

        if(!more)
        break;

        ax = (ax+l.rx-1)/l.rx;
        ay = (ay+l.ry-1)/l.ry;
        hx *= l.rx;
        hy *= l.ry;
    }

    // the vectors of FGMRES (V, Z), a vector of zeros, the partial sums, the scalars
    const long v = long(p->knox+2)*(p->knoy+2)*KB;
    cV.assign(cm+1,0);
    cZ.assign(cm,0);

    for(long &q : cV)
    {
    q = o;
    o += nh_up(v);
    }

    for(long &q : cZ)
    {
    q = o;
    o += nh_up(v);
    }

    czero = o; o += nh_up(v);
    cparts = (v+32*KB-1)/(32*KB);
    cpart = o; o += nh_up(5*(cparts+(cparts+95)/96));
    csc = o; o += 64;
    return o;
}

// the static fields: sigma of the interfaces, the boundary faces of the columns
void nhflow_device::nh_attach(lexer *p)
{
    if(!cnh)
    return;

    std::vector<double> v(p->knoz+1);
    for(int m=0; m<=p->knoz; ++m)
    v[m] = p->ZN[m+p->marge];

    if(bits==64) put<double>(NA_CZN,v.data(),p->knoz+1); else put<float>(NA_CZN,v.data(),p->knoz+1);

    int *cf = I + offI[NI_CNB];
    std::fill(cf,cf+4*NS,-1);

    for(long e=0; e<sbw; ++e)
    {
    const int *l = I + offI[NI_SBW] + 10*e;
    const long q = long(l[3]-p->imin)*p->jmax + (l[4]-p->jmin);
    cf[4*q + (l[7]==4 ? 0 : (l[7]==1 ? 1 : (l[7]==2 ? 2 : 3)))] = int(e);
    }

    std::vector<double> m1(NS,-1.0);
    if(bits==64) put<double>(NA_CWO,m1.data(),NS); else put<float>(NA_CWO,m1.data(),NS);
    chist = false;
    cfresh = false;
}

// ------------------------------------------------------------------------------------------------------------- the solver

void nhflow_device::nh_run(int kernel, int l, std::initializer_list<long> a, long n, int form, int col, int first, int slot)
{
    nhf_host_par K = *H0;
    const nh_level &L = cl[l];
    const nh_level &C = cl[std::min<size_t>(l+1,cl.size()-1)];
    K.ti[0] = L.nx; K.ti[1] = L.ny; K.ti[2] = C.nx; K.ti[3] = C.ny; K.ti[4] = L.rx; K.ti[5] = L.ry;
    K.ti[6] = col; K.ti[7] = first; K.ti[8] = slot; K.ti[9] = int(cparts);
    K.form = form;
    K.n = int(n);
    for(int m=0; m<4; ++m)
    K.r[45+m] = cy[m];

    int m = 0;
    for(long q : a)
    K.a[m++] = int(offF[NA_CMG] + q);

    run(kernel,K);
}

// the hierarchy: the coarse blocks and the inverses of the diagonal blocks of all levels
void nhflow_device::nh_build()
{
    for(int l=0; l<int(cl.size()); ++l)
    {
    nh_run(NHK_cinv,l,{cl[l].D,cl[l].V},long(cl[l].nx)*cl[l].ny);

    if(l+1<int(cl.size()))
    nh_run(NHK_ccrs,l,{cl[l].D,cl[l].O,cl[l+1].D,cl[l+1].O},long(cl[l+1].nx)*cl[l+1].ny);
    }
}

void nhflow_device::nh_vcycle(long b0, long x0)
{
    const int n = int(cl.size());

    auto half = [&](int l, long b, long x, int col, int first)
    {
        nh_run(NHK_csmo,l,{cl[l].O,cl[l].V,b,x},long((cl[l].ny+1)/2)*cl[l].nx,0,col,first);
    };

    for(int l=0; l<n; ++l)
    {
        const long b = l==0 ? b0 : cl[l].b, x = l==0 ? x0 : cl[l].x;

        if(l==n-1)
        {
        for(int s=0; s<8; ++s)
        {
        half(l,b,x,0,s==0 ? 1 : 0);
        half(l,b,x,1,0);
        }
        break;
        }

        half(l,b,x,0,1);
        half(l,b,x,1,0);
        nh_run(NHK_crst,l,{cl[l].O,x,cl[l+1].b},long(cl[l+1].nx)*cl[l+1].ny);
    }

    for(int l=n-2; l>=0; --l)
    {
        const long b = l==0 ? b0 : cl[l].b, x = l==0 ? x0 : cl[l].x;
        nh_run(NHK_cprl,l,{cl[l+1].x,x},long((cl[l].ny+1)/2)*cl[l].nx);
        half(l,b,x,0,0);
        half(l,b,x,1,0);
    }
}

// n sums of the partial sums into the scalars from slot, in two stages (nhk_csum)
void nhflow_device::nh_sum(int n, int form, int slot)
{
    nh_run(NHK_csum,0,{0,0,0,0,0,cpart,csc},n*((cparts+95)/96),form,0,n,slot);
    nh_run(NHK_csum,0,{0,0,0,0,0,cpart,csc},n,form,1,n,slot);
}

double nhflow_device::nh_scalar(int m) const
{
    return bits==64 ? ((const double*)F)[offF[NA_CMG]+csc+m] : double(((const float*)F)[offF[NA_CMG]+csc+m]);
}

// A x = b (b: level 0, cl[0].b), x (cl[0].x) from zero; r0, beta: the largest residual of a row and the 2-norm of b; stop: the
// largest residual of a row at the end; refresh: a new hierarchy.  The iterations; -1 the solve failed
int nhflow_device::nh_krylov(double r0, double beta, double stop, bool refresh, double &res)
{
    const long nc = long(cl[0].nx)*cl[0].ny;
    const long D = cl[0].D, O = cl[0].O, b = cl[0].b, x = cl[0].x;
    std::string err;
    int it = 0;
    bool fresh = false;
    double rlast = r0;
    std::vector<double> H((cm+1)*cm), cs(cm), sn(cm), g(cm+1), y(cm+4);

    const long z4[4] = {czero,czero,czero,czero};

    // form 0: w.v0 .. w.v(nv-1) into the scalars from slot, 1: w.w and the largest |w| into slot, slot+1; 2: as 0, and w.w
    // into slot+4
    auto dot = [&](long w, const long *v, int slot, int form, int nv)
    {
        nh_run(NHK_cdot,0,{w,v[0],v[1],v[2],v[3],cpart,csc},cparts,form,0,nv,slot);
        nh_sum(form==1 ? 2 : (form==2 ? 5 : nv),form,slot);
    };

    // the slots of the scalars: 0, 1 the norm and the maximum, nsub the norm after the last launch of nhk_csub, 8+l the
    // products with the vectors l >= 4, n0s-4 .. n0s-1 those with the first four, n0s the norm before
    const int nsub = 4, n0s = 8+cm+4;

    if(refresh)
    {
    nh_build();
    fresh = true;
    }

    res = r0;
    long rv = b;                // the residual of the start of the cycle

    for(int cyc=0; cyc<40; ++cyc)
    {
        // V0 = r/|r|: its norm from the sums on the device (slot 0)
        dot(rv,z4,0,1,0);
        nh_run(NHK_cscl,0,{rv,cV[0],0,0,0,0,csc},nc,1,0,0,0);

        const double target = 0.9*beta*stop/res;
        std::fill(g.begin(),g.end(),0.0);
        g[0] = beta;
        int jj = 0;

        while(jj<cm)
        {
            nh_vcycle(cV[jj],cZ[jj]);
            nh_run(NHK_capl,0,{D,O,cZ[jj],cV[jj+1],b},nc);

            // classical Gram-Schmidt, four vectors per launch; again where the norm drops below 1/sqrt(2) of the one before
            for(int l=0; l<=jj; ++l)
            H[l*cm+jj] = 0.0;

            double h1 = 0.0;

            for(int pass=0; pass<2; ++pass)
            {
                long v[4];

                // the products with the vectors; the launch of the first four adds the norm (n0s)
                for(int l=0; l<=jj; l+=4)
                {
                for(int q=0; q<4; ++q)
                v[q] = l+q<=jj ? cV[l+q] : czero;
                dot(cV[jj+1],v,l==0 ? n0s-4 : 8+l,l==0 ? 2 : 0,std::min(4,jj+1-l));
                }

                // the last launch adds the norm of the result
                for(int l=0; l<=jj; l+=4)
                {
                for(int q=0; q<4; ++q)
                v[q] = l+q<=jj ? cV[l+q] : czero;
                const bool last = l+4>jj;
                nh_run(NHK_csub,0,{cV[jj+1],v[0],v[1],v[2],v[3],cpart,csc},cparts,last ? 1 : 0,0,std::min(4,jj+1-l),l==0 ? n0s-4 : 8+l);

                if(last)
                nh_sum(1,0,nsub);
                }

                be->sync(err);
                ++nsync;

                if(!err.empty())
                return -1;

                for(int l=0; l<=jj; ++l)
                H[l*cm+jj] += nh_scalar(l<4 ? n0s-4+l : 8+l);

                const double n0 = nh_scalar(n0s), n1 = nh_scalar(nsub);
                h1 = sqrt(std::max(n1,0.0));

                if(!std::isfinite(n0) || !std::isfinite(n1))
                return -1;

                if(n1 > 0.5*n0)
                break;
            }

            H[(jj+1)*cm+jj] = h1;

            for(int l=0; l<jj; ++l)
            {
            const double t0 = cs[l]*H[l*cm+jj] + sn[l]*H[(l+1)*cm+jj];
            H[(l+1)*cm+jj] = -sn[l]*H[l*cm+jj] + cs[l]*H[(l+1)*cm+jj];
            H[l*cm+jj] = t0;
            }

            const double a0 = H[jj*cm+jj], a1 = H[(jj+1)*cm+jj];
            const double rr = sqrt(a0*a0 + a1*a1);
            cs[jj] = rr>0.0 ? a0/rr : 1.0;
            sn[jj] = rr>0.0 ? a1/rr : 0.0;
            H[jj*cm+jj] = rr;
            g[jj+1] = -sn[jj]*g[jj];
            g[jj] = cs[jj]*g[jj];
            ++jj;
            ++it;

            if(fabs(g[jj])<=target || h1<=0.0)
            break;

            if(jj<cm)
            nh_run(NHK_cscl,0,{cV[jj],0,0,0,0,0,csc},nc,0,0,0,nsub);
        }

        for(int l=jj-1; l>=0; --l)
        {
        double s = g[l];
        for(int q=l+1; q<jj; ++q)
        s -= H[l*cm+q]*y[q];
        y[l] = H[l*cm+l]!=0.0 ? s/H[l*cm+l] : 0.0;
        }

        for(int l=0; l<jj; l+=4)
        {
        long v[4];
        for(int q=0; q<4; ++q)
        {
        v[q] = l+q<jj ? cZ[l+q] : czero;
        cy[q] = l+q<jj ? y[l+q] : 0.0;
        }
        nh_run(NHK_cadd,0,{x,v[0],v[1],v[2],v[3]},nc,(cyc==0 && l==0) ? 1 : 0,0,std::min(4,jj-l));
        }

        // the true residual
        nh_run(NHK_capl,0,{D,O,x,cV[cm],b},nc,1);
        dot(cV[cm],z4,0,1,0);
        be->sync(err);
        ++nsync;

        beta = sqrt(std::max(nh_scalar(0),0.0));
        res = nh_scalar(1);

        if(!err.empty() || !std::isfinite(res) || !std::isfinite(beta))
        return -1;

        if(res<=stop || it>=300)
        break;

        // stall: the hierarchy of an earlier step no longer fits
        if(jj==cm && !fresh && res>0.1*rlast)
        {
        nh_build();
        fresh = true;
        ++creb;
        }

        rlast = res;
        rv = cV[cm];
    }

    if(fresh)
    cfresh = true;

    cwasfresh = fresh;
    return it;
}

// ------------------------------------------------------------------------------------------------------------- the step

// nh_faces: the discharges of phi on the faces
void nhflow_device::nh_faces(const nhf_host_par &H)
{
    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    K.r[46] = 0.577350269189626;
    const bool x = dir==1;
    int *k = K.a;
    k[0]=offF[x ? NA_SHX : NA_SHY]; k[1]=offF[x ? NA_CNX : NA_CNY]; k[2]=offF[NA_CPH]; k[3]=offF[NA_CPG]; k[4]=offF[NA_CWH];
    k[5]=offF[NA_BED]; k[6]=offF[NA_DZN]; k[7]=offF[NA_CZN]; k[8]=offF[x ? NA_DXP : NA_DYP]; k[9]=offF[NA_TLHC];
    k[10]=offB[x ? NB_FS1 : NB_FS2]; k[11]=offB[NB_FS4]; k[12]=offF[NA_SGE]; k[13]=scvn ? int(offF[x ? NA_CCX : NA_CCY]) : -1;
    run(NHK_cnq,K);
    }
}

// the rows of the columns: the residual (nhk_cres) or the blocks (nhk_casm)
void nhflow_device::nh_rows(const nhf_host_par &H, int kernel)
{
    nhf_host_par K = H;
    K.n = int(long(K.knox)*K.knoy);
    K.nj = K.knoy;
    K.r[46] = 0.577350269189626;
    K.r[54] = bits==32 ? 1.0e-6 : 1.0e-14;
    int *k = K.a;
    k[0]=offF[NA_SHX]; k[1]=offF[NA_SHY]; k[2]=offF[NA_SRX]; k[3]=offF[NA_SRY]; k[4]=offF[NA_SKX]; k[5]=offF[NA_SKY];
    k[6]=offF[NA_BED]; k[7]=offF[NA_SWL0]; k[8]=offF[NA_CWH]; k[9]=offF[NA_CAC]; k[10]=offF[NA_CPW]; k[11]=offF[NA_DXN];
    k[12]=offF[NA_DYN]; k[13]=offF[NA_DXP]; k[14]=offF[NA_DYP]; k[15]=offF[NA_DZN]; k[16]=offF[NA_CZN]; k[17]=offF[NA_SUD];
    k[18]=offF[NA_SVD]; k[19]=offF[NA_TLAU]; k[20]=offF[NA_TLAV]; k[21]=offF[NA_TLWD]; k[22]=offF[NA_SWLB];
    k[23]=int(offF[NA_CMG]+cl[0].D); k[24]=int(offF[NA_CMG]+cl[0].O); k[25]=offB[NB_FS4]; k[26]=offF[NA_SE0]; k[27]=offF[NA_CDE];
    k[28]=offF[NA_STX]; k[29]=offF[NA_STY]; k[30]=offF[NA_SQX]; k[31]=offF[NA_SQY]; k[32]=offF[NA_CPH]; k[33]=offF[NA_CWS];
    k[34]=int(offF[NA_CMG]+cl[0].b); k[35]=offF[NA_DEP]; k[36]=offI[NI_CNB]; k[37]=offF[NA_SBN]; k[38]=offF[NA_SBF];
    k[39]=offF[NA_SBQ]; k[40]=offI[NI_SBW]; k[41]=offF[NA_RZS]; k[42]=offF[NA_SGE];
    run(kernel,K);
}

template<class R> int nhflow_device::nh_islands(lexer *p)
{
    // nhflow_momentum_SI::nh_islands: the groups of dry columns whose open faces lead only to each other
    R *pw = (R*)F + offF[NA_CPW];
    const R *Hx = (const R*)F + offF[NA_SHX], *Hy = (const R*)F + offF[NA_SHY];
    const unsigned char *fs = B + offB[NB_FS4];
    const int nx = p->knox, ny = p->knoy;
    auto id = [&](int a, int b) { return long(a-p->imin)*p->jmax + (b-p->jmin); };
    std::atomic<int> ndry(0);

    host_par(nx,[&](int a0, int a1)
    {
        int m = 0;

        for(int a=a0; a<a1; ++a)
        for(int b=0; b<ny; ++b)
        if(fs[id(a,b)]>0 && pw[id(a,b)]<R(0.5))
        {
        pw[id(a,b)] = R(0);
        ++m;
        }

        ndry += m;
    });

    if(ndry==0)
    return 0;

    std::vector<char> mark(size_t(nx)*ny,0);
    std::vector<int> comp;
    int nisl = 0;

    for(int a0=0; a0<nx; ++a0)
    for(int b0=0; b0<ny; ++b0)
    {
        if(fs[id(a0,b0)]==0 || pw[id(a0,b0)]>R(0.5) || mark[size_t(a0)*ny+b0]!=0)
        continue;

        comp.assign(1,a0*ny+b0);
        mark[size_t(a0)*ny+b0] = 1;
        bool out = false;

        for(size_t q=0; q<comp.size(); ++q)
        {
            const int a = comp[q]/ny, b = comp[q]%ny;
            const bool open[4] = {Hx[id(a,b)]>R(0),Hx[id(a-1,b)]>R(0),Hy[id(a,b)]>R(0),Hy[id(a,b-1)]>R(0)};
            const int na[4] = {a+1,a-1,a,a}, nb[4] = {b,b,b+1,b-1};

            for(int f=0; f<4; ++f)
            {
                if(!open[f])
                continue;

                if(na[f]<0 || nb[f]<0 || na[f]>=nx || nb[f]>=ny || fs[id(na[f],nb[f])]==0 || pw[id(na[f],nb[f])]>R(0.5))
                {
                out = true;
                continue;
                }

                const size_t m = size_t(na[f])*ny + nb[f];

                if(mark[m]==0)
                {
                mark[m] = 1;
                comp.push_back(int(m));
                }
            }
        }

        if(!out)
        {
        for(int q : comp)
        pw[id(q/ny,q%ny)] = R(1.0e-6);
        ++nisl;
        }
    }

    return nisl;
}

// the new wet pattern from etaI (nh_solve): the columns that change
template<class R> int nhflow_device::nh_pattern(lexer *p)
{
    R *pw = (R*)F + offF[NA_CPW];
    const R *Hx = (const R*)F + offF[NA_SHX], *Hy = (const R*)F + offF[NA_SHY];
    const R *eta = (const R*)F + offF[NA_SETI], *dep = (const R*)F + offF[NA_DEP];
    const unsigned char *fs = B + offB[NB_FS4];
    std::atomic<int> change(0);
    csw.assign(NS,0);

    host_par(p->knox,[&](int a0, int a1)
    {
    int m = 0;

    for(int a=a0; a<a1; ++a)
    for(int b=0; b<p->knoy; ++b)
    {
        const long q = long(a-p->imin)*p->jmax + (b-p->jmin);

        if(fs[q]==0)
        continue;

        const bool coupled = Hx[q]>R(0) || Hx[q-p->jmax]>R(0) || Hy[q]>R(0) || Hy[q-1]>R(0);
        const bool wet = eta[q] + dep[q]>R(0) || !coupled;

        if(wet!=(pw[q]>R(0.5)))
        {
        pw[q] = wet ? R(1) : R(0);
        csw[q] = 1;
        ++m;
        }
    }

    change += m;
    });

    return change;
}

// a column that is dry in the pattern of the pass (wet at t^n), and its neighbours: hydrostatic for the rest of the step
// (nhflow_momentum_SI::nh_wdhyd); sw: the columns that changed in the pass before as well
template<class R> void nhflow_device::nh_wdhyd(lexer *p, bool sw)
{
    const R *pw = (const R*)F + offF[NA_CPW];
    R *act = (R*)F + offF[NA_CAC], *ph = (R*)F + offF[NA_CPH];
    const unsigned char *fs = B + offB[NB_FS4], *wet = B + offB[NB_WET];

    auto dry = [&](long q) { return fs[q]!=0 && ((wet[q]==1 && pw[q]<R(0.5)) || (sw && csw.size()==size_t(NS) && csw[q])); };

    host_par(p->knox,[&](int a0, int a1)
    {
    for(int a=a0; a<a1; ++a)
    for(int b=0; b<p->knoy; ++b)
    {
        const long q = long(a-p->imin)*p->jmax + (b-p->jmin);

        if(fs[q]==0 || !(act[q]>R(0.5)))
        continue;

        if(dry(q) || dry(q-p->jmax) || dry(q+p->jmax) || (p->j_dir==1 && (dry(q-1) || dry(q+1))))
        {
        act[q] = R(0);

        const long c = q*p->kmax - p->kmin;
            for(int m=0; m<p->knoz; ++m)
            ph[c+m] = R(0);
        }
    }
    });
}

// the columns whose rows changed their kind since the hierarchy was built (colpat of nh_solve_mg); set: keep the new ones
template<class R> int nhflow_device::nh_lagpat(lexer *p, bool set, long &nact)
{
    const R *pw = (const R*)F + offF[NA_CPW], *act = (const R*)F + offF[NA_CAC];
    const unsigned char *fs = B + offB[NB_FS4];
    std::atomic<int> n(0);
    std::atomic<long> na(0);

    if(clag.size()!=size_t(NS))
    {
    clag.assign(NS,-1);
    n = 1;
    }

    host_par(p->knox,[&](int a0, int a1)
    {
    int m = 0;
    long ma = 0;

    for(int a=a0; a<a1; ++a)
    {
    const long q0 = long(a-p->imin)*p->jmax - p->jmin;

        for(long q=q0; q<q0+p->knoy; ++q)
        {
        if(fs[q]==0)
        continue;

        const char c = char((pw[q]>R(0.5) ? 1 : (pw[q]>R(0) ? 4 : 0)) + (act[q]>R(0.5) ? 2 : 0));
        ma += act[q]>R(0.5) ? 1 : 0;
        m += c!=clag[q] ? 1 : 0;

        if(set)
        clag[q] = c;
        }
    }

    n += m;
    na += ma;
    });

    nact = na;
    return n;
}

// the coupled solve of the step.  A curvilinear grid that is not orthogonal: further solves with the explicit parts of the
// gradient of eta^{n+1} and of phi from the solve before (step_single, nhco_it)
void nhflow_device::nh_solve(lexer *p)
{
    nh_solve1(p,0);

    if(scvn && fail.empty())
    for(int it=1; it<=si->nhco_n && fail.empty(); ++it)
    {
    si_curv_corr(p,false);
    nh_solve1(p,it);
    }
}

// nh_curv_phi_corr: the explicit part of the discharges of phi of a grid that is not orthogonal, with phi of the step before
// (extrapolated) or of the solve before
void nhflow_device::nh_curv_corr(const nhf_host_par &H)
{
    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    const bool x = dir==1;
    int *k = K.a;
    k[0]=offF[x ? NA_SHX : NA_SHY]; k[1]=offF[x ? NA_CCX : NA_CCY]; k[2]=offF[NA_CPG]; k[3]=offF[NA_CWH]; k[4]=offF[NA_BED];
    k[5]=offF[NA_DZN]; k[6]=offF[NA_CZN]; k[7]=offF[NA_SGE]; k[8]=offB[x ? NB_FS1 : NB_FS2]; k[9]=offB[NB_FS4];
    k[10]=offB[NB_WET];
    run(NHK_ccor,K);
    }
}

// nh_solve: eta^{n+1} and the pressure of the step from the coupled system, the face discharges and the transport with them;
// nco > 0: a further solve of the step
void nhflow_device::nh_solve1(lexer *p, int nco)
{
    const double t0 = nh_now();
    std::string err;
    nhf_host_par H = si_par(p);
    H.si |= 1|128;
    H.r[45] = p->dt/std::max(p->dt_old,1.0e-20);

    // nh_prepare
    {
    nhf_host_par K = H;
    columns(K);
    int *k = K.a;
    k[0]=offF[NA_SWL0]; k[1]=offF[NA_CWH]; k[2]=offF[NA_CWO]; k[3]=offF[NA_CAC]; k[4]=offF[NA_CWS]; k[5]=offF[NA_OMF];
    k[6]=offF[NA_WH0]; k[7]=offF[NA_SWP]; k[8]=offF[NA_VISC]; k[9]=offF[NA_EV]; k[10]=offF[NA_DZN]; k[11]=offF[NA_DZP];
    k[12]=offB[NB_FS4]; k[13]=offB[NB_WET]; k[14]=offB[NB_DEEP];
    k[15]=offF[NA_RZS];
    K.form = nco>0 ? 1 : 0;
    run(NHK_cprep,K);
    }

    // the start
    {
    nhf_host_par K = H;
    columns(K);
    K.i0 = K.j0 = -1;
    K.ni = K.knox+2;
    K.nj = K.knoy+2;
    K.form = nco>0 ? 2 : (chist ? 0 : 1);
    int *k = K.a;
    k[0]=offF[NA_CDE]; k[1]=offF[NA_SE0]; k[2]=offF[NA_CEP]; k[3]=offF[NA_CPH]; k[4]=offF[NA_CPO]; k[5]=offF[NA_CPG];
    k[6]=offF[NA_CAC]; k[7]=offF[NA_SETI]; k[8]=offB[NB_FS4];
    run(NHK_cguess,K);
    chist = true;
    }

    if(scvn)
    nh_curv_corr(H);

    const int itwd = p->A537==1 ? 20 : 1;
    bool dryreg = false, restarted = false, allhyd = false;
    int its = 0, passes = 0, it1 = 0;
    double tabs = 0.0;

    // the last resort of the pattern: the step hydrostatic, from all wet (nh_solve)
    auto allhydro = [&]()
    {
        nh_reset();
        nh_allwet();
        const size_t R = bits/8;
        std::fill((char*)F+R*offF[NA_CAC],(char*)F+R*(offF[NA_CAC]+NS),0);
        allhyd = restarted = true;
        dryreg = false;
        cout<<"NHFLOW semi-implicit non-hydrostatic: wetting and drying not settled in "<<passes<<" passes, hydrostatic step"<<endl;
    };

    // the wet pattern of the start: that of the estimate (its solve on the device or on the host)
    be->sync(err);
    ++nsync;
    nh_pattern0(p,itwd);

    for(int itw=0; itw<itwd; ++itw)
    {
        ++passes;

        if(itwd>1 && !dryreg)
        { if(bits==64) nh_islands<double>(p); else nh_islands<float>(p); }

        if(dryreg)
        nh_dryrows();

        // hydrostatic next to the columns that are dry in the pattern of this pass
        if(itwd>1)
        { if(bits==64) nh_wdhyd<double>(p,itw>3); else nh_wdhyd<float>(p,itw>3); }

        // the residual of the state: the face discharges with it, the rows
        nh_faces(H);
        si_faces(p);
        nh_rows(H,NHK_cres);
        nh_rows(H,NHK_casm);
        nh_run(NHK_cdot,0,{cl[0].b,czero,czero,czero,czero,cpart,csc},cparts,1);
        nh_sum(2,1,0);

        // the first pass: the residual of the start with phi = 0, b + A (0, phi): the stop is relative to the smaller one of
        // the two (nh_solve_mg)
        const bool first = itw==0 && !dryreg;

        if(first)
        {
        nhf_host_par K = H;
        K.n = int(long(K.knox)*K.knoy);
        K.nj = K.knoy;
        K.form = 1;
        int *k = K.a;
        k[0]=int(offF[NA_CMG]+cV[0]); k[4]=offF[NA_CPH]; k[5]=offF[NA_CAC]; k[6]=offB[NB_FS4];
        run(NHK_cupd,K);
        nh_run(NHK_capl,0,{cl[0].D,cl[0].O,cV[0],cV[1],cl[0].b},long(cl[0].nx)*cl[0].ny,2);
        nh_run(NHK_cdot,0,{cV[1],czero,czero,czero,czero,cpart,csc},cparts,1);
        nh_sum(2,1,4);
        }

        be->sync(err);
        ++nsync;

        if(first)
        tabs = p->A506*nh_scalar(5);

        const double beta = sqrt(std::max(nh_scalar(0),0.0)), r0 = nh_scalar(1);
        bool ok = err.empty() && std::isfinite(beta) && std::isfinite(r0);
        const double stop = tabs>0.0 ? std::min(tabs,p->A506*r0) : p->A506*r0;

        if(first)
        tabs = stop;

        if(ok && r0>0.0)
        {
            // the hierarchy: as nh_solve_mg
            long nact = 0;
            const int pchg = bits==64 ? nh_lagpat<double>(p,false,nact) : nh_lagpat<float>(p,false,nact);
            // (a further solve of the step has the matrix of the one before)
            const bool refresh = !cfresh || pchg>0 || dryreg
                                 || (nco==0 && (clagc+1>=4 || fabs(p->dt/std::max(clagdt,1.0e-20) - 1.0)>0.1 || cit1>clagit+1));
            double res = 0.0;
            const int it = nh_krylov(r0,beta,stop,refresh,res);
            ok = it>=0;

            if(ok)
            {
            its += it;

            if(cwasfresh)
            { if(bits==64) nh_lagpat<double>(p,true,nact); else nh_lagpat<float>(p,true,nact); }

            if(itw==0 && nco==0)
            {
            it1 = it;

                if(cwasfresh)
                {
                clagc = 0;
                clagdt = p->dt;
                clagit = it;
                }

                else
                ++clagc;
            }

            cworst = std::max(cworst,res/r0);
            if(res>stop)
            ++cnconv;
            }
        }

        if(!ok)
        {
            if(itwd==1 || allhyd)
            {
            fail = "the coupled eta-phi system (A 520 > 0) has no finite solution";
            break;
            }

            // singular with the wet area in the dry rows as well: the step hydrostatic
            if(dryreg)
            {
            allhydro();
            itw = -1;
            continue;
            }

        dryreg = true;
        --itw;
        nh_reset();
        continue;
        }

        if(r0>0.0)
        {
        nhf_host_par K = H;
        K.n = int(long(K.knox)*K.knoy);
        K.nj = K.knoy;
        int *k = K.a;
        k[0]=int(offF[NA_CMG]+cl[0].x); k[1]=offF[NA_CDE]; k[2]=offF[NA_SE0]; k[3]=offF[NA_SETI]; k[4]=offF[NA_CPH];
        k[5]=offF[NA_CAC]; k[6]=offB[NB_FS4];
        run(NHK_cupd,K);
        }

        if(itwd==1)
        break;

        be->sync(err);
        ++nsync;
        const int change = bits==64 ? nh_pattern<double>(p) : nh_pattern<float>(p);

        if(change==0)
        break;

        // the pattern did not settle: from all wet and the start of the step
        if(itw==3 && !restarted)
        {
        nh_reset();
        nh_allwet();
        restarted = true;
        }

        // not settled after all passes
        if(itw==itwd-1 && !allhyd)
        {
        allhydro();
        itw = -1;
        }
    }

    if(nco==0)
    cit1 = it1;

    // the solution: the face discharges and the transport of the step
    nh_faces(H);
    si_faces(p,true);

    siters_nh += its;
    ++csolves;
    cpasses += passes;
    ctime += nh_now()-t0;
}

// the wet area of the mass rows at the start of the solve
void nhflow_device::nh_pattern0(lexer *p, int itwd)
{
    nh_allwet();

    if(itwd==1)
    return;

    if(sgstate==1 && bits==32)
    {
    if(sgallwet)
    return;

    float *pw = (float*)F + offF[NA_CPW];
    const float *e = (const float*)F + offF[NA_SGW];
    const int *E = I + offI[NI_SGE];
    for(long m=0; m<sgn; ++m)
    pw[E[4*m+1]] = e[m]>0.5f ? 1.0f : 0.0f;
    return;
    }

    int i,j;
    SLICELOOP4
    {
    const double v = si->psi->wd_pattern(i,j)>0.5 ? 1.0 : 0.0;
    if(bits==64) ((double*)F)[offF[NA_CPW]+IJ] = v; else ((float*)F)[offF[NA_CPW]+IJ] = float(v);
    }
}

void nhflow_device::nh_allwet()
{
    if(bits==64) std::fill((double*)F+offF[NA_CPW],(double*)F+offF[NA_CPW]+NS,1.0);
    else std::fill((float*)F+offF[NA_CPW],(float*)F+offF[NA_CPW]+NS,1.0f);
}

void nhflow_device::nh_dryrows()
{
    for(long q=0; q<NS; ++q)
    {
    if(bits==64) { double &v = ((double*)F)[offF[NA_CPW]+q]; if(v<0.5) v = 1.0e-6; }
    else { float &v = ((float*)F)[offF[NA_CPW]+q]; if(v<0.5f) v = 1.0e-6f; }
    }
}

// after a solve without a finite solution: the start eta^n, phi 0
void nhflow_device::nh_reset()
{
    std::string err;
    be->sync(err);
    const size_t R = bits/8;
    std::fill((char*)F+R*offF[NA_CDE],(char*)F+R*(offF[NA_CDE]+NS),0);
    std::fill((char*)F+R*offF[NA_CPH],(char*)F+R*(offF[NA_CPH]+N),0);
    std::copy((char*)F+R*offF[NA_SE0],(char*)F+R*(offF[NA_SE0]+NS),(char*)F+R*offF[NA_SETI]);
}

std::string nhflow_device::nh_info() const
{
    if(csolves==0)
    return "";

    char s[400];
    snprintf(s,sizeof(s),"non-hydrostatic: %ld coupled solves of eta and the pressure (%d levels, %d unknowns per column), %.2f iterations and "
             "%.2f passes each, %.3f ms each, the largest residual %.1e of the start, %ld rebuilt in the solve, %ld not converged",
             csolves,int(cl.size()),H0->knoz+1,double(siters_nh)/csolves,double(cpasses)/csolves,1.0e3*ctime/csolves,cworst,creb,cnconv);
    return s;
}
