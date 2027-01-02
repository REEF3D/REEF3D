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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"nhflow_si_nhmg.h"
#include<cmath>
#include<cstring>
#include<algorithm>
#include<iostream>
#include<cstdlib>

namespace
{
const int dix[5] = {0, 1,-1, 0, 0};
const int diy[5] = {0, 0, 0, 1,-1};

template<class T> MPI_Datatype mpitype();
template<> MPI_Datatype mpitype<float>() { return MPI_FLOAT; }
template<> MPI_Datatype mpitype<double>() { return MPI_DOUBLE; }

inline int hix(int ny, int ix, int iy) { return (ix+1)*(ny+2) + (iy+1); }

// the halo of one column of a vector with halo (nx+2) x (ny+2) x B from the ranks nb (-x, +x, -y, +y); one rank
// without neighbours: the halo stays zero (as with MPI_PROC_NULL)
template<class T> void halo(MPI_Comm comm, const int nb[4], bool alone, int B, int nx, int ny, std::vector<T> &v,
                            std::vector<T> &sbuf, std::vector<T> &rbuf)
{
    if(alone)
    return;

    auto strip = [&](bool xdir, int idx, bool get, std::vector<T> &buf)
    {
        const int n = xdir ? ny : nx;
        buf.resize((size_t)n*B);

        for(int m=0; m<n; ++m)
        {
            const int ix = xdir ? idx : m, iy = xdir ? m : idx;
            T *p = &v[(size_t)hix(ny,ix,iy)*B];

            if(get)
            memcpy(&buf[(size_t)m*B],p,B*sizeof(T));
            else
            memcpy(p,&buf[(size_t)m*B],B*sizeof(T));
        }
    };

    auto pass = [&](bool xdir, int send_idx, int dest, int recv_idx, int src, int tag)
    {
        const int n = (xdir ? ny : nx)*B;
        strip(xdir,send_idx,true,sbuf);
        rbuf.assign(n,T(0));
        MPI_Sendrecv(sbuf.data(),n,mpitype<T>(),dest,tag,rbuf.data(),n,mpitype<T>(),src,tag,comm,MPI_STATUS_IGNORE);

        if(src!=MPI_PROC_NULL)
        strip(xdir,recv_idx,false,rbuf);
    };

    pass(true,0,nb[0],nx,nb[1],7610);
    pass(true,nx-1,nb[1],-1,nb[0],7611);

    if(nb[2]!=MPI_PROC_NULL || nb[3]!=MPI_PROC_NULL || ny>1)
    {
    pass(false,0,nb[2],ny,nb[3],7612);
    pass(false,ny-1,nb[3],-1,nb[2],7613);
    }
}

// y[r] += sign sum_c a_rc x[c] over the nonzero pattern pat[r] of a block (a_rc stored at a[o])
template<class T, class U> inline void block_mul(int B, const std::vector<nhmg_pent> *pat, const T *a, const U *x, U *y, U sign)
{
    for(int r=0; r<B; ++r)
    {
        U t = 0;
        for(const nhmg_pent &e : pat[r])
        t += (U)a[e.o]*x[e.c];
        y[r] += sign*t;
    }
}


// the blocks of the coupled system with the mask of nh_mask (layout "arrow", nhflow_si_nhmg::layout), fixed-size kernels
// without the pattern lists: the loops over the rows r are vector loops, the sums of a row in the order of its columns.
// The diagonal block by columns (a_rc at c B + r); a neighbour block row 0 in full (B entries), then the coefficients of
// x_0, x_r and x_r+1 of the rows r (B entries each, 0 in row 0 and at r+1 = B). x has an entry behind its last one
// NB: the block size at compile time, 0: B at run time
template<int NB, class T, class U> inline void arrow_nb(int Brt, const T *__restrict a, const U *__restrict x, U *__restrict y, U sign)
{
    const int B = NB>0 ? NB : Brt;
    const T *__restrict a1 = a+B, *__restrict a2 = a+2*B, *__restrict a3 = a+3*B;
    U t = 0;
    for(int c=0; c<B; ++c)
    t += (U)a[c]*x[c];
    const U x0 = x[0];
    for(int r=0; r<B; ++r)
    y[r] += sign*((U)a1[r]*x0 + (U)a2[r]*x[r] + (U)a3[r]*x[r+1]);
    y[0] += sign*t;
}
// y -= the four neighbour blocks (a: +x, -x, +y, -y in this order) times their columns
template<int NB, class T> inline void arrow_nb4(int Brt, const T *__restrict a, const T *__restrict xe, const T *__restrict xw,
                                                const T *__restrict xn, const T *__restrict xs, T *__restrict y)
{
    const int B = NB>0 ? NB : Brt;
    const T *__restrict e = a, *__restrict w = a+4*B, *__restrict n = a+8*B, *__restrict s = a+12*B;
    T te = 0, tw = 0, tn = 0, ts = 0;
    for(int c=0; c<B; ++c)
    {
    te += e[c]*xe[c];
    tw += w[c]*xw[c];
    tn += n[c]*xn[c];
    ts += s[c]*xs[c];
    }
    const T e0 = xe[0], w0 = xw[0], n0 = xn[0], s0 = xs[0];
    for(int r=0; r<B; ++r)
    y[r] = y[r] - (e[B+r]*e0 + e[2*B+r]*xe[r] + e[3*B+r]*xe[r+1])
                - (w[B+r]*w0 + w[2*B+r]*xw[r] + w[3*B+r]*xw[r+1])
                - (n[B+r]*n0 + n[2*B+r]*xn[r] + n[3*B+r]*xn[r+1])
                - (s[B+r]*s0 + s[2*B+r]*xs[r] + s[3*B+r]*xs[r+1]);
    y[0] = y[0] - te - tw - tn - ts;
}
// t = a x, a by columns
template<int NB, class T, class U> inline void dense_cm(int Brt, const T *__restrict a, const U *__restrict x, U *__restrict t)
{
    const int B = NB>0 ? NB : Brt;
    for(int r=0; r<B; ++r)
    t[r] = (U)a[r]*x[0];
    for(int c=1; c<B; ++c)
    {
    const T *__restrict ac = a + c*B;
    const U xc = x[c];
    for(int r=0; r<B; ++r)
    t[r] += (U)ac[r]*xc;
    }
}
constexpr int nhmg_bmax = 64;       // the largest block of the arrow layout (local arrays of the kernels)

// y += sign a x for block d of a column: arrow layout by the fixed kernels, otherwise by the pattern
template<int NB, class T, class U> inline void bmulB(int B, bool arrow, int d, const std::vector<nhmg_pent> *pat, const T *a, const U *x, U *y, U sign)
{
    if(!arrow)
    block_mul<T,U>(B,pat,a,x,y,sign);

    else if(d==0)
    {
    U t[nhmg_bmax];
    dense_cm<NB,T,U>(B,a,x,t);
    for(int r=0; r<(NB>0 ? NB : B); ++r)
    y[r] += sign*t[r];
    }

    else
    arrow_nb<NB,T,U>(B,a,x,y,sign);
}

// f.template operator()<NB>() with NB = B for the common column sizes (K = 1 .. 10 layers), otherwise NB = 0
template<class F> inline void dispatchB(int B, F &&f)
{
    switch(B)
    {
    case 2: f.template operator()<2>(); return;
    case 3: f.template operator()<3>(); return;
    case 4: f.template operator()<4>(); return;
    case 5: f.template operator()<5>(); return;
    case 6: f.template operator()<6>(); return;
    case 7: f.template operator()<7>(); return;
    case 8: f.template operator()<8>(); return;
    case 9: f.template operator()<9>(); return;
    case 11: f.template operator()<11>(); return;
    default: f.template operator()<0>(); return;
    }
}

// the inverse of a B x B block a0 (row-major; LU with partial pivoting; a zero pivot: 1, as the LU of the column solves
// before); the right-hand sides (the unit vectors) together, so the loops over them are vector loops; a, x: B*B scratch,
// x holds the inverse (row-major)
template<int NB> void invert(int Brt, const double *a0, double *__restrict a, double *__restrict x)
{
    const int B = NB>0 ? NB : Brt;
    std::copy(a0,a0+B*B,a);

    for(int q=0; q<B*B; ++q)
    x[q] = 0.0;
    for(int r=0; r<B; ++r)
    x[r*B+r] = 1.0;

    for(int k=0; k<B; ++k)
    {
        int pr = k;
        double pm = fabs(a[k*B+k]);

        for(int r=k+1; r<B; ++r)
        if(fabs(a[r*B+k])>pm) { pm = fabs(a[r*B+k]); pr = r; }

        if(pr!=k)
        for(int c=0; c<B; ++c)
        {
        std::swap(a[k*B+c],a[pr*B+c]);
        std::swap(x[k*B+c],x[pr*B+c]);
        }

        const double d = a[k*B+k];

        if(d==0.0)
        {
        a[k*B+k] = 1.0;
        continue;
        }

        for(int r=k+1; r<B; ++r)
        {
            const double f = a[r*B+k]/d;

            if(f!=0.0)
            {
            for(int c=k+1; c<B; ++c)
            a[r*B+c] -= f*a[k*B+c];
            for(int c=0; c<B; ++c)
            x[r*B+c] -= f*x[k*B+c];
            }
        }
    }

    for(int k=B-1; k>=0; --k)
    {
        for(int c=k+1; c<B; ++c)
        {
        const double f = a[k*B+c];
        for(int e=0; e<B; ++e)
        x[k*B+e] -= f*x[c*B+e];
        }

        const double d = a[k*B+k];
        for(int e=0; e<B; ++e)
        x[k*B+e] /= d;
    }
}
}

// ---- the preconditioner in the precision T
template<class T> class nhflow_si_nhmg_core
{
public:
    struct level
    {
        int nx=0, ny=0;
        int rx=2, ry=2;         // coarsening ratio to the next level
        std::vector<T> A;       // 5 blocks per column (CS entries, the storage of level 0)
        std::vector<T> Di;      // the inverse of the diagonal block, by columns
        std::vector<T> x, b, r;     // with the halo of one column
        std::vector<T> kb, v1, w1, v2, w2;     // K-cycle
        std::vector<std::vector<nhmg_pent>> pat;      // the columns c of row r of block d that can be nonzero: pat[d*B + r]
    };

    MPI_Comm comm;
    int B=0, BB=0, CS=0;
    int offs[5];
    int nb[4];
    bool alone = true;
    std::vector<level> L;
    std::vector<T> sbuf, rbuf, tmp, tmp2;
    const nhflow_si_nhmg *o = nullptr;     // the options

    void setup(MPI_Comm cm, int b, int nx, int ny, const int n[4], bool aln, const nhflow_si_nhmg *par)
    {
        comm = cm; B = b; BB = B*B; alone = aln; o = par;
        CS = o->CS;
        for(int q=0; q<5; ++q) offs[q] = o->offs[q];
        for(int q=0; q<4; ++q) nb[q] = n[q];

        // the levels and their coarsening ratios of nhflow_si_nhmg::setup
        const int gnl = (int)o->rat.size() + 1;
        int ax = nx, ay = ny;

        L.assign(gnl,level());
        ax = nx; ay = ny;

        for(int l=0; l<gnl; ++l)
        {
        level &v = L[l];
        v.nx = ax;
        v.ny = ay;
        v.A.assign((size_t)ax*ay*CS,T(0));
        v.Di.assign((size_t)ax*ay*BB,T(0));
        v.x.assign((size_t)(ax+2)*(ay+2)*B + 1,T(0));     // one entry more: the kernels read x[r+1] in the last row
        v.b = v.x;
        v.r = v.x;

        // the K-cycle vectors only on the levels it corrects (1 .. nl-2)
        if(o->kcycle && l>0 && l<gnl-1)
        v.kb = v.v1 = v.w1 = v.v2 = v.w2 = v.x;

            if(l<gnl-1)
            {
            v.rx = o->rat[l].first;
            v.ry = o->rat[l].second;
            ax = (ax+v.rx-1)/v.rx;
            ay = (ay+v.ry-1)/v.ry;
            }
        }

        tmp.assign(B,T(0));
        tmp2.assign(B,T(0));
    }

    // the levels from the level-0 blocks (double) and their pattern: the Galerkin sums in double, the blocks and the
    // inverses of the diagonal blocks stored in T
    void build(const std::vector<double> &A0, const std::vector<std::vector<nhmg_pent>> &pat0)
    {
        // fine: level 0 (A0) and then the double sums of the coarse levels (fd, cd)
        std::vector<double> fd, cdv, inv(BB), sc(BB), dg(BB);
        const int *sd = o->slot.data();      // the places of the diagonal block
        const bool ar = o->arrow;
        const double *fine = A0.data();
        L[0].pat = pat0;

        // the widths of the columns of the level in fine columns, with those of the neighbouring ranks
        std::vector<double> wx(L[0].nx+2,1.0), wy(L[0].ny+2,1.0);

        for(int l=0; l<(int)L.size(); ++l)
        {
            level &f = L[l];
            const size_t nc = (size_t)f.nx*f.ny;

            for(size_t q=0; q<nc*CS; ++q)
            f.A[q] = (T)fine[q];

            // the diagonal block: in full at the start of the column
            dispatchB(B,[&]<int NB>()
            {
            for(size_t q=0; q<nc; ++q)
            {
            const double *a = &fine[q*CS];
            for(int e=0; e<BB; ++e)
            dg[e] = a[sd[e]];
            invert<NB>(B,dg.data(),sc.data(),inv.data());
            T *Dq = &f.Di[q*BB];
            for(int r=0; r<B; ++r)
            for(int c=0; c<B; ++c)
            Dq[c*B+r] = (T)inv[r*B+c];
            }
            });

            if(l+1==(int)L.size())
            break;

            // the coarse operator: the blocks of the fine columns of an aggregate summed, a coupling within the aggregate
            // into its diagonal block; its pattern: block d (> 0) of the fine one, the diagonal block the union
            level &c = L[l+1];
            std::vector<double> &coarse = cdv;
            coarse.assign((size_t)c.nx*c.ny*CS,0.0);

            for(int ix=0; ix<f.nx; ++ix)
            for(int iy=0; iy<f.ny; ++iy)
            {
                const int Ix = ix/f.rx, Iy = iy/f.ry;

                for(int d=0; d<5; ++d)
                {
                    const double *a = &fine[(size_t)(ix*f.ny + iy)*CS + offs[d]];
                    const int jx = ix + dix[d], jy = iy + diy[d];
                    int dc;

                    if(jx<0 || jx>=f.nx || jy<0 || jy>=f.ny)
                    dc = d;

                    else
                    {
                    const int Jx = jx/f.rx, Jy = jy/f.ry;
                    dc = 0;
                    if(Jx==Ix+1) dc = 1;
                    if(Jx==Ix-1) dc = 2;
                    if(Jy==Iy+1) dc = 3;
                    if(Jy==Iy-1) dc = 4;
                    }

                    // the stored entries (r B + c, place) of block d; into the full diagonal block or the same place of
                    // block d (the same pattern)
                    double *t = &coarse[(size_t)(Ix*c.ny + Iy)*CS + offs[dc]];
                    if(ar && (dc>0 || d==0))
                    {
                    // the same places (also the zeros of the layout)
                    const int nb = d==0 ? BB : 4*B;
                    for(int e=0; e<nb; ++e)
                    t[e] += a[e];
                    }
                    else if(dc==0)
                    for(const auto &e : o->sl[d])
                    t[sd[e.first]] += a[e.second];
                    else
                    for(const auto &e : o->sl[d])
                    t[e.second] += a[e.second];
                }
            }

            // the couplings of the coarse columns: the sum of the fine ones is that of the fine distance dx, too stiff by the
            // factor of coarsening; scaled to the distance of the coarse columns, the rest of the coupling to the diagonal
            // block (the row sums stay)
            std::vector<double> cwx, cwy;
            widths(f.nx,f.rx,wx,cwx,0);
            widths(f.ny,f.ry,wy,cwy,1);

            for(int Ix=0; Ix<c.nx; ++Ix)
            for(int Iy=0; Iy<c.ny; ++Iy)
            {
                double *a = &coarse[(size_t)(Ix*c.ny + Iy)*CS];

                for(int d=1; d<5; ++d)
                {
                    const bool xd = d<3;
                    const std::vector<double> &w = xd ? wx : wy, &cw = xd ? cwx : cwy;
                    const int I = xd ? Ix : Iy, rr = xd ? f.rx : f.ry, nf = xd ? f.nx : f.ny;

                    if(rr==1)
                    continue;

                    // the fine columns on both sides of the face, with the halo at place 0 and n+1 (widths)
                    const int q = (d==1 || d==3) ? std::min(rr*(I+1),nf) : rr*I;
                    const double fc = (w[q] + w[q+1])/((d==1 || d==3) ? cw[I+1] + cw[I+2] : cw[I] + cw[I+1]);

                    double *t = a + offs[d];
                    for(const auto &e : o->sl[d])
                    {
                    a[sd[e.first]] += (1.0-fc)*t[e.second];
                    t[e.second] *= fc;
                    }
                }
            }

            wx.swap(cwx);
            wy.swap(cwy);

            c.pat = f.pat;
            for(int r=0; r<B; ++r)
            {
                std::vector<char> u(B,0);
                for(int d=0; d<5; ++d)
                for(const nhmg_pent &e : f.pat[(size_t)d*B + r])
                u[e.c] = 1;

                std::vector<nhmg_pent> &p0 = c.pat[r];
                p0.clear();
                for(int cc=0; cc<B; ++cc)
                if(u[cc]) p0.push_back({cc,sd[r*B+cc]});
            }

            fd.swap(cdv);
            fine = fd.data();
        }
    }

    // cw: the widths of the coarse columns of one direction (dir 0 x, 1 y) from those of the fine ones, w: place 0 and
    // n+1 the columns of the neighbouring ranks (at the end of the domain: as the last one)
    void widths(int n, int r, const std::vector<double> &w, std::vector<double> &cw, int dir)
    {
        const int nc = (n+r-1)/r;
        cw.assign(nc+2,0.0);

        for(int q=0; q<n; ++q)
        cw[q/r+1] += w[q+1];

        cw[0] = cw[1];
        cw[nc+1] = cw[nc];

        if(!alone)
        {
        const int lo = nb[2*dir], up = nb[2*dir+1];
        double a = cw[1], b = cw[nc];
        MPI_Sendrecv(&a,1,MPI_DOUBLE,lo,7620+dir,&cw[nc+1],1,MPI_DOUBLE,up,7620+dir,comm,MPI_STATUS_IGNORE);
        MPI_Sendrecv(&b,1,MPI_DOUBLE,up,7622+dir,&cw[0],1,MPI_DOUBLE,lo,7622+dir,comm,MPI_STATUS_IGNORE);
        }
    }

    void exchange(level &l, std::vector<T> &v) { halo<T>(comm,nb,alone,B,l.nx,l.ny,v,sbuf,rbuf); }

    void smooth(int lev, int sweeps, bool zero=false)
    {
        // zero: x = 0 on entry, the first half-sweep has no neighbour products (the same result)
        level &v = L[lev];
        const bool ar = o->arrow;
        T tl[nhmg_bmax];
        T *tp = B<=nhmg_bmax ? tl : tmp.data();

        for(int s=0; s<sweeps; ++s)
        for(int colour=0; colour<2; ++colour)
        {
            const bool first = zero && s==0 && colour==0;

            if(!first)
            exchange(v,v.x);

            // the columns of this colour only: (ix + iy) & 1 == colour
            dispatchB(B,[&]<int NB>()
            {
            for(int ix=0; ix<v.nx; ++ix)
            for(int iy=((ix^colour)&1); iy<v.ny; iy+=2)
            {
                const size_t q = (size_t)(ix*v.ny + iy);
                const T *bb = &v.b[(size_t)hix(v.ny,ix,iy)*B];
                T *xc = &v.x[(size_t)hix(v.ny,ix,iy)*B];

                if(first)
                {
                dense_cm<NB,T,T>(B,&v.Di[q*BB],bb,xc);
                continue;
                }

                for(int r=0; r<(NB>0 ? NB : B); ++r)
                tp[r] = bb[r];

                if(ar)
                arrow_nb4<NB,T>(B,&v.A[q*CS + offs[1]],xc+(v.ny+2)*B,xc-(v.ny+2)*B,xc+B,xc-B,tp);

                else
                for(int d=1; d<5; ++d)
                {
                    const T *a = &v.A[q*CS + offs[d]];
                    const T *xx = &v.x[(size_t)hix(v.ny,ix+dix[d],iy+diy[d])*B];
                    block_mul<T,T>(B,&v.pat[(size_t)d*B],a,xx,tp,T(-1));
                }

                dense_cm<NB,T,T>(B,&v.Di[q*BB],tp,xc);
            }
            });
        }
    }

    // r = b - A x; skip >= 0: the colour relaxed last (its columns solved with the current neighbours: r = 0 there), the
    // columns at a rank face computed in full (the colours of the ranks need not match there)
    // one: after one sweep from x = 0 the colour relaxed first holds A_0 x = b, its residual is that of the neighbours alone
    void residual(int lev, int skip=-1, bool one=false)
    {
        level &v = L[lev];
        const bool ar = o->arrow;
        exchange(v,v.x);

        dispatchB(B,[&]<int NB>()
        {
        for(int ix=0; ix<v.nx; ++ix)
        for(int iy=0; iy<v.ny; ++iy)
        {
            const size_t q = (size_t)(ix*v.ny + iy);
            T *rr = &v.r[(size_t)hix(v.ny,ix,iy)*B];

            if(skip>=0 && ((ix+iy)&1)==skip && (alone || (ix>0 && ix<v.nx-1 && iy>0 && iy<v.ny-1)))
            {
            for(int r=0; r<B; ++r)
            rr[r] = T(0);
            continue;
            }

            if(ar && one && ((ix+iy)&1)!=skip)
            {
            const T *xc = &v.x[(size_t)hix(v.ny,ix,iy)*B];
            for(int r=0; r<(NB>0 ? NB : B); ++r)
            rr[r] = T(0);
            arrow_nb4<NB,T>(B,&v.A[q*CS + offs[1]],xc+(v.ny+2)*B,xc-(v.ny+2)*B,xc+B,xc-B,rr);
            continue;
            }

            const T *bb = &v.b[(size_t)hix(v.ny,ix,iy)*B];

            for(int r=0; r<B; ++r)
            rr[r] = bb[r];

            for(int d=0; d<5; ++d)
            {
                const T *a = &v.A[q*CS + offs[d]];
                const T *xx = &v.x[(size_t)hix(v.ny,ix+dix[d],iy+diy[d])*B];
                bmulB<NB,T,T>(B,ar,d,&v.pat[(size_t)d*B],a,xx,rr,T(-1));
            }
        }
        });
    }

    void cycle(int lev)
    {
        level &v = L[lev];
        std::fill(v.x.begin(),v.x.end(),T(0));

        if(lev==(int)L.size()-1)
        {
        smooth(lev,o->ncoarse,true);
        return;
        }

        smooth(lev,o->npre,true);
        residual(lev,(o->fused && o->npre>0) ? 1 : -1,o->fused && o->npre==1);

        level &c = L[lev+1];
        std::fill(c.b.begin(),c.b.end(),T(0));

        for(int ix=0; ix<v.nx; ++ix)
        for(int iy=0; iy<v.ny; ++iy)
        {
            T *__restrict cb = &c.b[(size_t)hix(c.ny,ix/v.rx,iy/v.ry)*B];
            const T *__restrict rr = &v.r[(size_t)hix(v.ny,ix,iy)*B];
            for(int r=0; r<B; ++r)
            cb[r] += rr[r];
        }

        if(o->kcycle && lev+1<(int)L.size()-1)
        kcorrect(lev+1);
        else
        cycle(lev+1);

        const T w = (T)o->omega_c;
        for(int ix=0; ix<v.nx; ++ix)
        for(int iy=0; iy<v.ny; ++iy)
        {
            T *__restrict xx = &v.x[(size_t)hix(v.ny,ix,iy)*B];
            const T *__restrict cx = &c.x[(size_t)hix(c.ny,ix/v.rx,iy/v.ry)*B];
            for(int r=0; r<B; ++r)
            xx[r] += w*cx[r];
        }

        smooth(lev,o->npost);
    }

    void apply(int lev, std::vector<T> &x, std::vector<T> &y)
    {
        level &v = L[lev];
        const bool ar = o->arrow;
        exchange(v,x);

        dispatchB(B,[&]<int NB>()
        {
        for(int ix=0; ix<v.nx; ++ix)
        for(int iy=0; iy<v.ny; ++iy)
        {
            const size_t q = (size_t)(ix*v.ny + iy);
            T *yy = &y[(size_t)hix(v.ny,ix,iy)*B];
            std::fill(yy,yy+B,T(0));

            for(int d=0; d<5; ++d)
            {
                const T *a = &v.A[q*CS + offs[d]];
                const T *xx = &x[(size_t)hix(v.ny,ix+dix[d],iy+diy[d])*B];
                bmulB<NB,T,T>(B,ar,d,&v.pat[(size_t)d*B],a,xx,yy,T(1));
            }
        }
        });
    }

    void dots(int lev, const std::vector<T> *const *u, const std::vector<T> *const *w, int n, double *res)
    {
        level &v = L[lev];

        for(int k=0; k<n; ++k)
        {
            double s = 0.0;
            for(int ix=0; ix<v.nx; ++ix)
            for(int iy=0; iy<v.ny; ++iy)
            {
                const size_t h = (size_t)hix(v.ny,ix,iy)*B;
                for(int r=0; r<B; ++r)
                s += (double)(*u[k])[h+r]*(double)(*w[k])[h+r];
            }
            res[k] = s;
        }

        MPI_Allreduce(MPI_IN_PLACE,res,n,MPI_DOUBLE,MPI_SUM,comm);
    }

    // K-cycle (Notay): the coarse-level correction by two steps of GCR on A_lev e = b_lev, preconditioned by the cycle
    // of the level; the second step only when the first leaves more than ktol of |b|^2
    void kcorrect(int lev)
    {
        level &v = L[lev];
        v.kb = v.b;

        cycle(lev);
        v.v1 = v.x;
        apply(lev,v.v1,v.w1);

        double d[3];
        {
        const std::vector<T> *u[3] = {&v.w1,&v.w1,&v.kb};
        const std::vector<T> *w[3] = {&v.w1,&v.kb,&v.kb};
        dots(lev,u,w,3,d);
        }

        const double rho1 = d[0];
        if(rho1<=0.0)
        return;

        const double a1 = d[1]/rho1;
        const double rn2 = d[2] - d[1]*d[1]/rho1;     // |b - a1 w1|^2

        if(rn2 <= o->ktol*d[2])
        {
            for(size_t q=0; q<v.x.size(); ++q)
            v.x[q] = (T)(a1*v.v1[q]);
            return;
        }

        for(size_t q=0; q<v.b.size(); ++q)
        v.b[q] = (T)(v.kb[q] - a1*v.w1[q]);

        cycle(lev);
        v.v2 = v.x;
        apply(lev,v.v2,v.w2);

        {
        const std::vector<T> *u[3] = {&v.w1,&v.w2,&v.w2};
        const std::vector<T> *w[3] = {&v.w2,&v.w2,&v.b};
        dots(lev,u,w,3,d);
        }

        const double g = d[0]/rho1;
        const double rho2 = d[1] - d[0]*d[0]/rho1;            // |w2 - g w1|^2
        const double a2 = rho2>1.0e-300*d[1] ? d[2]/rho2 : 0.0;    // (w2 - g w1).r2 = w2.r2 (r2 orthogonal to w1)

        for(size_t q=0; q<v.x.size(); ++q)
        v.x[q] = (T)(a1*v.v1[q] + a2*(v.v2[q] - g*v.v1[q]));
    }

    template<class Z> void vcycle(const double *r, Z *z)
    {
        level &v = L[0];
        std::fill(v.b.begin(),v.b.end(),T(0));

        for(int ix=0; ix<v.nx; ++ix)
        for(int iy=0; iy<v.ny; ++iy)
        {
        T *bb = &v.b[(size_t)hix(v.ny,ix,iy)*B];
        const double *rr = &r[(size_t)(ix*v.ny + iy)*B];
        for(int t=0; t<B; ++t)
        bb[t] = (T)rr[t];
        }

        cycle(0);

        for(int ix=0; ix<v.nx; ++ix)
        for(int iy=0; iy<v.ny; ++iy)
        {
        const T *xx = &v.x[(size_t)hix(v.ny,ix,iy)*B];
        Z *zz = &z[(size_t)(ix*v.ny + iy)*B];
        for(int t=0; t<B; ++t)
        zz[t] = (Z)xx[t];
        }
    }
};

template class nhflow_si_nhmg_core<float>;
template class nhflow_si_nhmg_core<double>;

// ---- level 0 and the interface
void nhflow_si_nhmg::setup(MPI_Comm cm, int b, int nx, int ny, const int n[4], const std::vector<char> *mask, double hx, double hy)
{
    comm = cm;
    B = b;
    BB = B*B;
    nx0 = nx;
    ny0 = ny;

    for(int q=0; q<4; ++q)
    nb[q] = n[q]>=0 ? n[q] : MPI_PROC_NULL;

    alone = true;
    for(int q=0; q<4; ++q)
    if(nb[q]!=MPI_PROC_NULL)
    alone = false;

    // the neighbours across a rank face must have the same number of columns along it (Cartesian partition)
    {
    int mine[2] = {ny, nx}, other[4] = {-1,-1,-1,-1};
    MPI_Sendrecv(&mine[0],1,MPI_INT,nb[0],7600,&other[1],1,MPI_INT,nb[1],7600,comm,MPI_STATUS_IGNORE);
    MPI_Sendrecv(&mine[0],1,MPI_INT,nb[1],7601,&other[0],1,MPI_INT,nb[0],7601,comm,MPI_STATUS_IGNORE);
    MPI_Sendrecv(&mine[1],1,MPI_INT,nb[2],7602,&other[3],1,MPI_INT,nb[3],7602,comm,MPI_STATUS_IGNORE);
    MPI_Sendrecv(&mine[1],1,MPI_INT,nb[3],7603,&other[2],1,MPI_INT,nb[2],7603,comm,MPI_STATUS_IGNORE);

    int bad = 0;
    for(int q=0; q<2; ++q)
    if(nb[q]!=MPI_PROC_NULL && other[q]!=ny) bad = 1;
    for(int q=2; q<4; ++q)
    if(nb[q]!=MPI_PROC_NULL && other[q]!=nx) bad = 1;

    int gbad = 0;
    MPI_Allreduce(&bad,&gbad,1,MPI_INT,MPI_MAX,comm);

    if(gbad)
    {
    int rank; MPI_Comm_rank(comm,&rank);
    if(rank==0)
    std::cout<<"!!! NHFLOW A 510 11/12/13 with A 520 > 0: the multigrid of the coupled system needs a Cartesian partition (the same columns across rank faces) !!!"<<std::endl;
    exit(1);
    }
    }

    layout(mask);
    A0.assign((size_t)nx*ny*CS,0.0);
    done0.assign((size_t)nx*ny,1);
    xh0.assign((size_t)(nx+2)*(ny+2)*B + 1,0.0);
    nz0.assign((size_t)5*BB,0);
    cf.reset();
    cd.reset();

    // the levels: the direction of the closer columns alone where the other one is 1.5 times as far or more, otherwise
    // both; the same on all ranks
    rat.clear();
    int ax = nx, ay = ny;
    double ex = hx, ey = hy;

    while(rat.size()<29)
    {
    int m[2] = {ax, ay}, big[2];
    MPI_Allreduce(m,big,2,MPI_INT,MPI_MAX,comm);
    int more = (ax>2 || ay>2) ? 1 : 0, all = 0;
    MPI_Allreduce(&more,&all,1,MPI_INT,MPI_MIN,comm);

        if(!all)
        break;

    const bool cx = big[0]>1 && (big[1]==1 || ex<1.5*ey), cy = big[1]>1 && (big[0]==1 || ey<1.5*ex);
    rat.push_back({cx ? 2 : 1, cy ? 2 : 1});
    ax = cx ? (ax+1)/2 : ax;
    ay = cy ? (ay+1)/2 : ay;
    ex *= cx ? 2.0 : 1.0;
    ey *= cy ? 2.0 : 1.0;
    }

    nlev = (int)rat.size() + 1;
}

int nhflow_si_nhmg::levels() const
{
    return nlev;
}

void nhflow_si_nhmg::zero()
{
    // the arrow layout: set_column writes every entry of its column, the columns without it are zeroed in pattern()
    // or by their first set()
    if(arrow)
    {
    std::fill(done0.begin(),done0.end(),0);
    return;
    }

    std::fill(A0.begin(),A0.end(),0.0);
    std::fill(nz0.begin(),nz0.end(),0);
}

void nhflow_si_nhmg::zero_column(size_t q)
{
    std::fill(A0.begin()+q*CS,A0.begin()+(q+1)*CS,0.0);
    done0[q] = 1;
}

void nhflow_si_nhmg::mark_all()
{
    make_dense();
    std::fill(nz0.begin(),nz0.end(),1);
}

void nhflow_si_nhmg::layout(const std::vector<char> *mask)
{
    // the diagonal block in full, the others by the mask (all without one); the entries of a block in row-major order
    dense = (mask==nullptr);
    slot.assign((size_t)5*BB,-1);
    sl.assign(5,std::vector<std::pair<int,int>>());
    CS = 0;

    for(int d=0; d<5; ++d)
    {
        offs[d] = CS;
        int n = 0;

        for(int e=0; e<BB; ++e)
        if(d==0 || dense || (*mask)[(size_t)d*BB + e])
        {
        slot[(size_t)d*BB + e] = n;
        sl[d].push_back({e,n});
        ++n;
        }

        CS += n;
    }

    // the entries of the blocks outside the stored pattern (set_column)
    offp.assign(5,std::vector<int>());
    for(int d=0; d<5; ++d)
    for(int e=0; e<BB; ++e)
    if(slot[(size_t)d*BB + e]<0)
    offp[d].push_back(e);

    // the arrow layout: the neighbour blocks hold exactly row 0 and c = 0, r, r+1 of the rows r >= 1 (the mask of
    // nhflow_momentum_SI::nh_mask). Their places for the kernels arrow_nb: row 0, then the coefficients of c = 0, of c = r
    // and of c = r+1 of all rows (B entries each, those of row 0 and of r+1 = B stay zero); the diagonal block by columns.
    // Environment NHMG_GENERIC: the pattern lists (check)
    arrow = !dense && B<=nhmg_bmax && getenv("NHMG_GENERIC")==nullptr;
    for(int d=1; d<5 && arrow; ++d)
    for(int r=0; r<B; ++r)
    for(int c=0; c<B; ++c)
    if((slot[(size_t)d*BB + r*B + c]>=0) != (r==0 || c==0 || c==r || c==r+1))
    arrow = false;

    if(arrow)
    {
        CS = 0;
        for(int d=0; d<5; ++d)
        {
            offs[d] = CS;
            CS += d==0 ? BB : 4*B;

            for(auto &e : sl[d])
            {
            const int r = e.first/B, c = e.first%B;
            e.second = d==0 ? c*B + r : (r==0 ? c : (c==0 ? B + r : (c==r ? 2*B + r : 3*B + r)));
            slot[(size_t)d*BB + e.first] = e.second;
            }
        }
    }
}

void nhflow_si_nhmg::make_dense()
{
    // an entry outside the mask (or block() wanted): every block in full, the values kept; the preconditioner new
    if(dense)
    return;

    if(arrow)
    {
    // the arrow layout keeps no record of its zeros
    for(size_t q=0; q<done0.size(); ++q)
    if(!done0[q])
    zero_column(q);

    for(int d=0; d<5; ++d)
    for(const auto &e : sl[d])
    nz0[(size_t)d*BB + e.first] = 1;
    }

    const std::vector<double> old = A0;
    const std::vector<int> os = slot;
    const int ocs = CS;
    int ooffs[5];
    for(int d=0; d<5; ++d) ooffs[d] = offs[d];

    layout(nullptr);
    A0.assign((size_t)nx0*ny0*CS,0.0);

    for(size_t q=0; q<(size_t)nx0*ny0; ++q)
    for(int d=0; d<5; ++d)
    for(int e=0; e<BB; ++e)
    if(os[(size_t)d*BB + e]>=0)
    A0[q*CS + offs[d] + slot[(size_t)d*BB + e]] = old[q*ocs + ooffs[d] + os[(size_t)d*BB + e]];

    cf.reset();
    cd.reset();
}

void nhflow_si_nhmg::set_column(int ix, int iy, int nd, const double *A, int r0, double s)
{
    // an entry outside the stored pattern that is not zero: every block in full (make_dense), then as set()
    if(!dense)
    for(int d=0; d<nd; ++d)
    for(const int e : offp[d])
    if(A[(size_t)d*BB + e]!=0.0)
    {
    make_dense();
    d = nd;
    break;
    }

    double *col = &A0[(size_t)(ix*ny0 + iy)*CS];
    char *nz = nz0.data();

    if(arrow)
    {
        done0[(size_t)(ix*ny0 + iy)] = 1;

        for(int r=0; r<B; ++r)
        {
        const double f = r>=r0 ? s : 1.0;
        for(int c=0; c<B; ++c)
        col[c*B+r] = f*A[r*B+c];
        }

        for(int d=1; d<5; ++d)
        {
            double *c0 = col + offs[d];

            if(d>=nd)
            {
            std::fill(c0,c0+4*B,0.0);
            continue;
            }

            const double *Ad = A + (size_t)d*BB;
            const double f0 = r0>0 ? 1.0 : s;
            for(int c=0; c<B; ++c)
            c0[c] = f0*Ad[c];

            c0[B] = c0[2*B] = c0[3*B] = c0[4*B-1] = 0.0;
            for(int r=1; r<B; ++r)
            {
            const double f = r>=r0 ? s : 1.0;
            c0[B+r] = f*Ad[r*B];
            c0[2*B+r] = f*Ad[r*B+r];
            if(r+1<B)
            c0[3*B+r] = f*Ad[r*B+r+1];
            }
        }
        return;
    }

    for(int d=0; d<nd; ++d)
    {
        const double *Ad = A + (size_t)d*BB;
        double *cd = col + offs[d];
        char *nzd = nz + (size_t)d*BB;

        for(const auto &e : sl[d])
        {
            const double v = Ad[e.first];

            if(v!=0.0)
            {
            cd[e.second] = (e.first>=r0*B) ? v*s : v;
            nzd[e.first] = 1;
            }
        }
    }
}

void nhflow_si_nhmg::scale_rows(int ix, int iy, int d, int r0, double s)
{
    double *a = &A0[(size_t)(ix*ny0 + iy)*CS + offs[d]];

    for(int r=r0; r<B; ++r)
    for(int c=0; c<B; ++c)
    {
    const int sl0 = slot[(size_t)d*BB + r*B + c];
    if(sl0>=0)
    a[sl0] *= s;
    }
}

void nhflow_si_nhmg::pattern()
{
    if(arrow)
    {
    for(size_t q=0; q<done0.size(); ++q)
    if(!done0[q])
    zero_column(q);

    pat0.assign((size_t)5*B,std::vector<nhmg_pent>());     // not read
    return;
    }

    pat0.assign((size_t)5*B,std::vector<nhmg_pent>());

    for(int d=0; d<5; ++d)
    for(int r=0; r<B; ++r)
    for(int c=0; c<B; ++c)
    if(nz0[(size_t)d*BB + r*B + c])
    pat0[(size_t)d*B + r].push_back({c,slot[(size_t)d*BB + r*B + c]});
}

void nhflow_si_nhmg::finalize(bool refresh)
{
    pattern();

    if(single && !cf)
    {
    cf = std::make_shared<nhflow_si_nhmg_core<float>>();
    cf->setup(comm,B,nx0,ny0,nb,alone,this);
    refresh = true;
    }

    if(!single && !cd)
    {
    cd = std::make_shared<nhflow_si_nhmg_core<double>>();
    cd->setup(comm,B,nx0,ny0,nb,alone,this);
    refresh = true;
    }

    if(single)
    {
    cd.reset();      // the double levels only when used
    if(refresh) cf->build(A0,pat0);
    }

    else
    {
    cf.reset();
    if(refresh) cd->build(A0,pat0);
    }
}

template<class X> void nhflow_si_nhmg::product(const X *x, double *y)
{
    dispatchB(B,[&]<int NB>()
    {
    const int N = NB>0 ? NB : B;

    for(int ix=0; ix<nx0; ++ix)
    for(int iy=0; iy<ny0; ++iy)
    {
    double *__restrict h = &xh0[(size_t)hix(ny0,ix,iy)*B];
    const X *__restrict xx = &x[(size_t)(ix*ny0 + iy)*B];
    for(int r=0; r<N; ++r)
    h[r] = (double)xx[r];
    }

    halo<double>(comm,nb,alone,B,nx0,ny0,xh0,sbuf,rbuf);

    for(int ix=0; ix<nx0; ++ix)
    for(int iy=0; iy<ny0; ++iy)
    {
        double *yy = &y[(size_t)(ix*ny0 + iy)*B];
        std::fill(yy,yy+N,0.0);

        for(int d=0; d<5; ++d)
        {
            const double *a = &A0[(size_t)(ix*ny0 + iy)*CS + offs[d]];
            const double *xx = &xh0[(size_t)hix(ny0,ix+dix[d],iy+diy[d])*B];
            bmulB<NB,double,double>(B,arrow,d,&pat0[(size_t)d*B],a,xx,yy,1.0);
        }
    }
    });
}

void nhflow_si_nhmg::matvec(const double *x, double *y) { product(x,y); }
void nhflow_si_nhmg::matvec(const float *x, double *y) { product(x,y); }

void nhflow_si_nhmg::vcycle(const double *r, double *z)
{
    if(single)
    {
    cf->o = this;
    cf->vcycle(r,z);
    }

    else
    {
    cd->o = this;
    cd->vcycle(r,z);
    }
}

void nhflow_si_nhmg::vcycle(const double *r, float *z)
{
    cf->o = this;
    cf->vcycle(r,z);
}
