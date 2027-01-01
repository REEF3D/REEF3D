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

#include"reefmg_planes.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<cstring>

#define RST __restrict__

//  SIMD by the vector extensions of gcc and clang: 4 floats with NEON and SSE, 8 with AVX
#if defined(__AVX__)
enum {VL=8};
#else
enum {VL=4};
#endif
enum {YMAX=64*2048};                 // nz nj at most (setup)
typedef float vfl __attribute__((vector_size(VL*4)));
typedef float vfu __attribute__((vector_size(VL*4),aligned(4),may_alias));
static inline vfl ld(const float *p) {return *(const vfu*)p;}
static inline void st(float *p, vfl v) {*(vfu*)p=v;}

namespace
{
struct tick {double &a,t; tick(double &x):a(x),t(MPI_Wtime()){} ~tick(){a+=MPI_Wtime()-t;}};
}

//  the pointers of one colour of one plane
struct reefmg_planes::strip
{
    const float *cn,*cs,*cw,*ce,*n0,*s0,*w0,*e0,*t0,*g,*d,*q,*a,*b;   // columns
    const float *ti;
    const float *un,*us,*uw,*ue;                                      // the other colour around them
    const float *fl;                                                  // layers
    int nz; long nj;
};

inline reefmg_planes::strip reefmg_planes::mk(const level &L, int i, int c, const float *un, const float *us, const float *uo) const
{
    strip s;
    const float *x=L.col.data()+L.cc(i,c);
    const long n=L.ccol;
    const int sh=L.sh(i,c);
    s.cn=x; s.cs=x+n; s.cw=x+2*n; s.ce=x+3*n; s.n0=x+4*n; s.s0=x+5*n; s.w0=x+6*n; s.e0=x+7*n;
    s.t0=x+8*n; s.g=x+9*n; s.d=x+10*n; s.q=x+11*n; s.a=x+12*n; s.b=x+13*n;
    s.ti=L.ti.data()+L.pc(i,c);
    s.un=un; s.us=us; s.uw=uo+sh; s.ue=uo-1+sh;
    s.fl=fl.data(); s.nz=L.nz; s.nj=L.nj;
    return s;
}

//  column solves of a strip: rhs = f - S(u) (F with f, S with the neighbours), stored in q with Q. Row by row, so that
//  every array is read from its first to its last entry; the forward sweep stays in the first-level cache
template<bool F,bool S,bool Q,class strip>
static void solve_strip(const strip &s, const float *RST f, float *RST x, float *RST q)
{
    alignas(64) static thread_local float y[YMAX];
    const int nz=s.nz;
    const long nj=s.nj;
    const float *RST cg=s.g,*RST cd=s.d,*RST cq=s.q,*RST ca=s.a,*RST cb=s.b;

    for(int k=0;k<nz;++k)
    {
        const long o=long(k)*nj;
        const float *RST cn=k==0?s.n0:s.cn,*RST cs=k==0?s.s0:s.cs,*RST cw=k==0?s.w0:s.cw,*RST ce=k==0?s.e0:s.ce;
        const float *RST un=s.un+o,*RST us=s.us+o,*RST uw=s.uw+o,*RST ue=s.ue+o,*RST ti=s.ti+o;
        const float *RST ym=k==0?y:y+o-nj;
        float *RST yk=y+o;
        const float *l=s.fl+10*k;
        const float l0=l[0],l1=l[1],l2=l[2],l3=l[3],l4=l[4];
#pragma GCC unroll 2
        for(long m=0;m<nj;m+=VL)
        {
            vfl r = F ? ld(f+o+m) : vfl{};
            if(S) {r -= ld(cn+m)*ld(un+m); r -= ld(cs+m)*ld(us+m); r -= ld(cw+m)*ld(uw+m); r -= ld(ce+m)*ld(ue+m);}
            if(Q) st(q+o+m,r);
            if(k>0)
            {
                vfl lo = ld(cg+m)*l0; lo += ld(cd+m)*l1; lo += ld(cq+m)*l2; lo += ld(ca+m)*l3; lo += ld(cb+m)*l4;
                r -= lo*ld(ym+m);
            }
            st(yk+m,r*ld(ti+m));
        }
    }
    {
        const long o=long(nz-1)*nj;
        for(long m=0;m<nj;m+=VL) st(x+o+m,ld(y+o+m));
    }
    for(int k=nz-2;k>=0;--k)
    {
        const long o=long(k)*nj;
        const float *RST ti=s.ti+o,*RST yk=y+o,*RST xp=x+o+nj,*RST ct=s.t0;
        float *RST xo=x+o;
        const float *l=s.fl+10*k+5;
        const float l0=l[0],l1=l[1],l2=l[2],l3=l[3],l4=l[4];
#pragma GCC unroll 2
        for(long m=0;m<nj;m+=VL)
        {
            vfl up;
            if(k>0) {up = ld(cg+m)*l0; up += ld(cd+m)*l1; up += ld(cq+m)*l2; up += ld(ca+m)*l3; up += ld(cb+m)*l4;}
            else up = ld(ct+m);
            st(xo+m,ld(yk+m)-(up*ld(ti+m))*ld(xp+m));
        }
    }
}

//  r = a + sg S(u), a: r itself (A) or 0
template<bool A,bool NEG,class strip>
static inline void couple_strip(const strip &s, float *RST r)
{
    const long nj=s.nj;
    for(int k=0;k<s.nz;++k)
    {
        const long o=long(k)*nj;
        const float *RST cn=k==0?s.n0:s.cn,*RST cs=k==0?s.s0:s.cs,*RST cw=k==0?s.w0:s.cw,*RST ce=k==0?s.e0:s.ce;
        const float *RST un=s.un+o,*RST us=s.us+o,*RST uw=s.uw+o,*RST ue=s.ue+o;
        float *RST ro=r+o;
#pragma GCC unroll 2
        for(long m=0;m<nj;m+=VL)
        {
            vfl v = A ? ld(ro+m) : vfl{};
            if(NEG) {v -= ld(cn+m)*ld(un+m); v -= ld(cs+m)*ld(us+m); v -= ld(cw+m)*ld(uw+m); v -= ld(ce+m)*ld(ue+m);}
            else    {v += ld(cn+m)*ld(un+m); v += ld(cs+m)*ld(us+m); v += ld(cw+m)*ld(uw+m); v += ld(ce+m)*ld(ue+m);}
            st(ro+m,v);
        }
    }
}

//  a natural row of n entries from the rows of its two colours
static inline void weave(float *RST o, const float *RST a, const float *RST b, int n)
{
    for(int e=0;e<n/2;++e) {o[2*e]=a[e]; o[2*e+1]=b[e];}
    if(n&1) o[n-1]=a[n/2];
}

reefmg_planes::reefmg_planes() {}
reefmg_planes::~reefmg_planes() {close();}

void reefmg_planes::close()
{
    int fin=0;
    delete co;
    co=nullptr;
    MPI_Finalized(&fin);
    if(comm!=MPI_COMM_NULL && !fin) MPI_Comm_free(&comm);
    comm=MPI_COMM_NULL;
}

//  the halo is three columns deep: the blocks have to be as wide
bool reefmg_planes::fits(MPI_Comm cart, int nx, int ny, int nz)
{
    int np,dims[3]={1,1,1},per[3]={0,0,0},crd[3]={0,0,0};
    MPI_Comm_size(cart,&np);
    if(np>1)
    {
        int nd;
        MPI_Cartdim_get(cart,&nd);
        MPI_Cart_get(cart,nd,dims,per,crd);
        if(nd<2) dims[1]=1;
    }
    int loc[3]={nx,ny,(ny+2*H+1)/2+8<YMAX/64?1:0},glo[3];
    MPI_Allreduce(loc,glo,3,MPI_INT,MPI_MIN,cart);
    return !((dims[0]>1 && glo[0]<4) || (dims[1]>1 && glo[1]<4) || glo[2]==0 || nz<2 || nz>60);
}

bool reefmg_planes::setup(MPI_Comm cart, int nx, int ny, int nz, const double *dxn, const double *dyn)
{
    close();
    MPI_Comm_dup(cart,&comm);
    int np,me;
    MPI_Comm_size(comm,&np);
    MPI_Comm_rank(comm,&me);
    nbx0=nbx1=nby0=nby1=MPI_PROC_NULL;
    int npx=1,npy=1,cx=0,cy=0;
    int dims[3]={1,1,1},crd[3]={0,0,0};
    if(np>1)
    {
        int nd;
        MPI_Cartdim_get(comm,&nd);
        int per[3]={0,0,0};
        MPI_Cart_get(comm,nd,dims,per,crd);
        npx=dims[0]; npy=nd>1?dims[1]:1; cx=crd[0]; cy=nd>1?crd[1]:0;
        MPI_Cart_shift(comm,0,1,&nbx0,&nbx1);
        if(nd>1) MPI_Cart_shift(comm,1,1,&nby0,&nby1);
    }

    if(!fits(comm,nx,ny,nz))
    return false;

    MPI_Comm crow,ccol;              // the ranks along x, along y
    MPI_Comm_split(comm,cy,cx,&crow);
    MPI_Comm_split(comm,cx,cy,&ccol);

    double sl[3]={0,0,double(nx)*ny},sg[3];
    for(int i=0;i<nx;++i) sl[0]+=dxn[i+1]*ny;
    for(int j=0;j<ny;++j) sl[1]+=dyn[j+1]*nx;
    MPI_Allreduce(sl,sg,3,MPI_DOUBLE,MPI_SUM,comm);
    double Hx=sg[0]/sg[2],Hy=sg[1]/sg[2];

    lev.clear();
    int ax=nx,ay=ny,rx=1,ry=1;
    for(;;)
    {
        lev.emplace_back();
        level &L=lev.back();
        const int l=int(lev.size())-1;
        L.nx=ax; L.ny=ay; L.nz=nz; L.rx=rx; L.ry=ry;
        L.nr=ay+2*H;
        L.nj=((L.nr+1)/2+7)/8*8;
        L.pl=long(L.nj)*nz;
        int ox=0,oy=0;
        MPI_Exscan(&ax,&ox,1,MPI_INT,MPI_SUM,crow); if(cx==0) ox=0;
        MPI_Exscan(&ay,&oy,1,MPI_INT,MPI_SUM,ccol); if(cy==0) oy=0;
        L.par=(ox+oy)&1;
        const size_t n=size_t(ax+2*H)*2*L.pl+VL;
        L.ccol=long(ax+2*H)*2*L.nj;
        L.cn2=size_t(ax+2*H)*L.nr;
        if(l>0||inner) {L.u.assign(n,0.0f); L.f.assign(n,0.0f);}
        L.ti.assign(n,0.0f);
        L.col.assign(size_t(L.ccol)*NS+VL,0.0f);
        L.cold.assign(L.cn2*NC,0.0);

        L.hx.assign(ax+2,0.0); L.hy.assign(ay+2,0.0);
        if(l==0)
        {
            for(int i=0;i<ax+2;++i) L.hx[i]=dxn[i];
            for(int j=0;j<ay+2;++j) L.hy[j]=dyn[j];
        }
        else
        {
            level &F=lev[l-1];
            for(int i=0;i<F.nx;++i) L.hx[i/rx+1]+=F.hx[i+1];
            for(int j=0;j<F.ny;++j) L.hy[j/ry+1]+=F.hy[j+1];
            L.hx[0]=L.hx[1]; L.hx[ax+1]=L.hx[ax];
            L.hy[0]=L.hy[1]; L.hy[ay+1]=L.hy[ay];
            MPI_Status s;
            MPI_Sendrecv(&L.hx[1],1,MPI_DOUBLE,nbx0,1,&L.hx[ax+1],1,MPI_DOUBLE,nbx1,1,comm,&s);
            MPI_Sendrecv(&L.hx[ax],1,MPI_DOUBLE,nbx1,2,&L.hx[0],1,MPI_DOUBLE,nbx0,2,comm,&s);
            MPI_Sendrecv(&L.hy[1],1,MPI_DOUBLE,nby0,3,&L.hy[ay+1],1,MPI_DOUBLE,nby1,3,comm,&s);
            MPI_Sendrecv(&L.hy[ay],1,MPI_DOUBLE,nby1,4,&L.hy[0],1,MPI_DOUBLE,nby0,4,comm,&s);

            //  the interpolation: the coarse cell of a fine one and the second one, in the halo as the neighbour
            //  has them (its blocks may have an odd size)
            auto table=[&](int nf,int nc,int r,int lo,int hi,std::vector<int> &I,std::vector<int> &A)
            {
                int nl=nf,nh=nf;                                   // the size of the neighbour blocks
                MPI_Sendrecv(&nf,1,MPI_INT,hi,5,&nl,1,MPI_INT,lo,5,comm,&s);
                MPI_Sendrecv(&nf,1,MPI_INT,lo,6,&nh,1,MPI_INT,hi,6,comm,&s);
                I.assign(nf+2*H,0); A.assign(nf+2*H,0);
                for(int i=-H;i<nf+H;++i)
                {
                    int o=i,base=0;
                    if(i<0 && lo!=MPI_PROC_NULL) {o=i+nl; base=-((nl+r-1)/r);}
                    if(i>=nf && hi!=MPI_PROC_NULL) {o=i-nf; base=nc;}
                    const int fl=o>=0?o/r:-((-o+r-1)/r);
                    int c=base+fl,a=c;
                    if(r==2) a=((o&1)==0)?c-1:c+1;
                    //  the wall: the value of the cell itself
                    if(lo==MPI_PROC_NULL) {c=std::max(c,0); a=std::max(a,0);}
                    if(hi==MPI_PROC_NULL) {c=std::min(c,nc-1); a=std::min(a,nc-1);}
                    I[i+H]=std::max(-3,std::min(nc+2,c)); A[i+H]=std::max(-3,std::min(nc+2,a));
                }
            };
            table(F.nx,ax,rx,nbx0,nbx1,F.ci,F.ca);
            table(F.ny,ay,ry,nby0,nby1,F.cj,F.cb);
            F.regj=true;
            for(int j=-3;j<F.ny+3;++j)
            {
                const int o=j+64*ry,c=o/ry-64,a=ry==2?((o&1)==0?c-1:c+1):c;
                const int lo=nby0==MPI_PROC_NULL?0:-3,hi=nby1==MPI_PROC_NULL?ay-1:ay+2;
                if(std::max(lo,std::min(hi,c))!=F.cj[j+H]||std::max(lo,std::min(hi,a))!=F.cb[j+H]) F.regj=false;
            }
        }

        //  the next level: both directions, or the finer one alone until the cells are near square. A direction with
        //  neighbour ranks keeps 4 columns
        int lc[2]={ax,ay},gl[2];
        MPI_Allreduce(lc,gl,2,MPI_INT,MPI_MIN,comm);
        const int mx=npx>1?7:2,my=npy>1?7:2;
        bool tx=gl[0]>=8||(gl[0]>=mx&&gl[1]>=8),ty=gl[1]>=8||(gl[1]>=my&&gl[0]>=8);
        //  one rank: down to one or two columns (water deeper than the basin is wide)
        if(np==1) {tx=gl[0]>=3; ty=gl[1]>=3;}
        rx=tx?2:1; ry=ty?2:1;
        if(tx&&ty) {const double r=Hx/Hy; if(r>1.41421356) rx=1; if(r<0.70710678) ry=1;}
        if(rx==1&&ry==1) break;
        if(rx==2) {ax=(ax+1)/2; Hx*=2;}
        if(ry==2) {ay=(ay+1)/2; Hy*=2;}
    }
    MPI_Comm_free(&crow);
    MPI_Comm_free(&ccol);

    const level &F=lev[0];
    rf.assign(size_t(nx+2*H)*2*F.pl+VL,0.0f);
    rb.assign(size_t(nx+2*H)*F.pl+VL,0.0f);
    Cv[0]=rb; Cv[1]=rb;
    Z.clear();
    const size_t m=size_t(std::max(nx,ny)+2*H)*3*std::max(nz,int(NC))*2;
    sbuf.assign(2*m,0.0f); rbuf.assign(2*m,0.0f);

    if(np>1)
    gather_setup(npy,cx,cy);
    return true;
}

void reefmg_planes::layers(const double *s, const double *A, const double *B, const double *C)
{
    const int nz=lev[0].nz;
    ls.assign(s,s+nz); lA.assign(A,A+nz); lB.assign(B,B+nz); lC.assign(C,C+nz);
    //  lower coupling -(s2 B - sxx C), upper one -(s2 A + sxx C): the factors of g, d, q, a, b
    fl.assign(size_t(nz)*10,0.0f);
    for(int k=0;k<nz;++k)
    {
        float *l=&fl[size_t(k)*10];
        l[0]=float(-B[k]); l[1]=float(-s[k]*B[k]); l[2]=float(-s[k]*s[k]*B[k]); l[3]=float( C[k]); l[4]=float( s[k]*C[k]);
        l[5]=float(-A[k]); l[6]=float(-s[k]*A[k]); l[7]=float(-s[k]*s[k]*A[k]); l[8]=float(-C[k]); l[9]=float(-s[k]*C[k]);
    }
}

//  the halo, depth columns deep and with its corners, of the colours c0 .. c1-1 of v (v: colour c of plane i at
//  ((i+H) stride + (c-c0) pl), stride (c1-c0) pl)
void reefmg_planes::halo(const level &L, float *v, long stride, int c0, int c1, int depth)
{
    tick t(t_halo);
    const int nx=L.nx,ny=L.ny,nz=L.nz;
    const long nj=L.nj;
    MPI_Request rq[4];
    int n=0;
    if(nbx0!=MPI_PROC_NULL||nbx1!=MPI_PROC_NULL)
    {
        const int m=int(depth*stride);
        MPI_Irecv(v+long(H-depth)*stride,m,MPI_FLOAT,nbx0,11,comm,&rq[n++]);
        MPI_Irecv(v+long(H+nx)*stride,m,MPI_FLOAT,nbx1,12,comm,&rq[n++]);
        MPI_Isend(v+long(H+nx-depth)*stride,m,MPI_FLOAT,nbx1,11,comm,&rq[n++]);
        MPI_Isend(v+long(H)*stride,m,MPI_FLOAT,nbx0,12,comm,&rq[n++]);
        MPI_Waitall(n,rq,MPI_STATUSES_IGNORE);
        n=0;
    }
    if(nby0==MPI_PROC_NULL&&nby1==MPI_PROC_NULL) return;

    //  the entries of the columns j = j0 .. j0+depth-1
    auto each=[&](int j0,auto &&f)
    {
        long m=0;
        for(int i=-depth;i<nx+depth;++i)
        for(int c=c0;c<c1;++c)
        {
            float *w=v+long(i+H)*stride+long(c-c0)*L.pl;
            const int sh=L.sh(i,c);
            for(int j=j0;j<j0+depth;++j)
            if(((j+H-sh)&1)==0)
            {
                float *x=w+(j+H-sh)/2;
                for(int k=0;k<nz;++k) f(x[long(k)*nj],m++);
            }
        }
        return m;
    };
    float *s0=sbuf.data(),*s1=s0+sbuf.size()/2,*r0=rbuf.data(),*r1=r0+rbuf.size()/2;
    const long m0=each(0,[&](float &x,long m){s0[m]=x;});
    const long m1=each(ny-depth,[&](float &x,long m){s1[m]=x;});
    const long g0=each(-depth,[](float &,long){}),g1=each(ny,[](float &,long){});
    MPI_Irecv(r0,int(g0),MPI_FLOAT,nby0,13,comm,&rq[n++]);
    MPI_Irecv(r1,int(g1),MPI_FLOAT,nby1,14,comm,&rq[n++]);
    MPI_Isend(s1,int(m1),MPI_FLOAT,nby1,13,comm,&rq[n++]);
    MPI_Isend(s0,int(m0),MPI_FLOAT,nby0,14,comm,&rq[n++]);
    MPI_Waitall(n,rq,MPI_STATUSES_IGNORE);
    if(nby0!=MPI_PROC_NULL) each(-depth,[&](float &x,long m){x=r0[m];});
    if(nby1!=MPI_PROC_NULL) each(ny,[&](float &x,long m){x=r1[m];});
}

//  the numbers of the columns in the halo, three deep
void reefmg_planes::halo_columns(level &L)
{
    tick t(t_halo);
    const int D=3,nr=L.nr;
    const size_t mx=size_t(D)*nr*NC,my=size_t(D)*(L.nx+2*D)*NC,m=std::max(mx,my);
    if(dbuf.size()<4*m) dbuf.resize(4*m);
    double *s0_=dbuf.data(),*s1_=s0_+m,*r0=s1_+m,*r1=r0+m;
    MPI_Status s;
    if(nbx0!=MPI_PROC_NULL||nbx1!=MPI_PROC_NULL)
    {
        auto pl=[&](int c,int i){return &L.cold[size_t(c)*L.cn2+size_t(i+H)*nr];};
        for(int c=0;c<NC;++c)
        {
            std::memcpy(s0_+size_t(c)*D*nr,pl(c,0),size_t(D)*nr*sizeof(double));
            std::memcpy(s1_+size_t(c)*D*nr,pl(c,L.nx-D),size_t(D)*nr*sizeof(double));
        }
        MPI_Sendrecv(s0_,int(mx),MPI_DOUBLE,nbx0,21,r1,int(mx),MPI_DOUBLE,nbx1,21,comm,&s);
        MPI_Sendrecv(s1_,int(mx),MPI_DOUBLE,nbx1,22,r0,int(mx),MPI_DOUBLE,nbx0,22,comm,&s);
        for(int c=0;c<NC;++c)
        {
            if(nbx1!=MPI_PROC_NULL) std::memcpy(pl(c,L.nx),r1+size_t(c)*D*nr,size_t(D)*nr*sizeof(double));
            if(nbx0!=MPI_PROC_NULL) std::memcpy(pl(c,-D),r0+size_t(c)*D*nr,size_t(D)*nr*sizeof(double));
        }
    }
    if(nby0!=MPI_PROC_NULL||nby1!=MPI_PROC_NULL)
    {
        auto each=[&](int j0,double *w,bool put)
        {
            size_t n=0;
            for(int c=0;c<NC;++c)
            for(int i=-D;i<L.nx+D;++i)
            {
                double *x=&L.cold[size_t(c)*L.cn2+size_t(i+H)*nr+j0+H];
                for(int j=0;j<D;++j,++n) {if(put) x[j]=w[n]; else w[n]=x[j];}
            }
        };
        each(0,s0_,false); each(L.ny-D,s1_,false);
        MPI_Sendrecv(s0_,int(my),MPI_DOUBLE,nby0,23,r1,int(my),MPI_DOUBLE,nby1,23,comm,&s);
        MPI_Sendrecv(s1_,int(my),MPI_DOUBLE,nby1,24,r0,int(my),MPI_DOUBLE,nby0,24,comm,&s);
        if(nby1!=MPI_PROC_NULL) each(L.ny,r1,true);
        if(nby0!=MPI_PROC_NULL) each(-D,r0,true);
    }
}

//  the columns j = j0 .. j1-1 of plane i for the smoother: their numbers in single precision and the reciprocal pivots of
//  their matrices, formed in double
void reefmg_planes::smoother_columns(level &L, int i, int j0, int j1)
{
    const int nz=L.nz,nr=L.nr;
    const double *P[NC];
    const bool buf=(&L==&lev[0] && !full && i>=0 && i<L.nx && j0==0);       // (the halo columns have j0 < 0 or ny)
    for(int m=0;m<NC;++m) P[m]=buf?&cbuf[size_t(m)*nr]:&L.cold[size_t(m)*L.cn2+size_t(i+H)*nr];
    for(int c=0;c<2;++c)
    {
        const int sh=L.sh(i,c),e0=(j0+H-sh+1)/2,e1=(j1+H-sh+1)/2;
        for(int m=0;m<NS;++m)
        {
            const double *RST x=P[m]+sh;
            float *RST y=&L.col[size_t(m)*L.ccol+L.cc(i,c)];
            for(int jj=e0;jj<e1;++jj) y[jj]=float(x[2*jj]);
        }
    }

    if(uprow.size()<size_t(2)*nr) uprow.resize(size_t(2)*nr);
    const double *RST cg=P[g],*RST cd=P[d],*RST cq=P[q],*RST ca=P[a],*RST cb=P[b],*RST ch=P[h],*RST cp=P[p0],*RST ct=P[t0];
    double *RST u=uprow.data(),*RST v=u+nr;
    for(int k=0;k<nz;++k)
    {
        const double s=ls[k],A=lA[k],B=lB[k],C=lC[k],top=k<nz-1?1.0:0.0;
        if(k==0)
        for(int j=j0+H;j<j1+H;++j) {v[j]=cp[j]!=0.0?1.0/cp[j]:0.0; u[j]=ct[j]*v[j];}
        else
        for(int j=j0+H;j<j1+H;++j)
        {
            const double s2=cg[j]+s*(cd[j]+s*cq[j]),sx=ca[j]+s*cb[j];
            const double p=ch[j]+s2*(A+B)+(s2*B-sx*C)*u[j];
            v[j]=p!=0.0?1.0/p:0.0;
            u[j]=-top*(s2*A+sx*C)*v[j];
        }
        for(int c=0;c<2;++c)
        {
            const int sh=L.sh(i,c),e0=(j0+H-sh+1)/2,e1=(j1+H-sh+1)/2;
            float *RST t=&L.ti[L.pc(i,c)+long(k)*L.nj];
            const double *RST w=v+sh;
            for(int jj=e0;jj<e1;++jj) t[jj]=float(w[2*jj]);
        }
    }
}

//  the same for the columns of the halo
void reefmg_planes::smoother_halo(level &L)
{
    for(int i=-3;i<L.nx+3;++i)
    if(i<0||i>=L.nx)
    smoother_columns(L,i,-3,L.ny+3);
    else
    {
        if(nby0!=MPI_PROC_NULL) smoother_columns(L,i,-3,0);
        if(nby1!=MPI_PROC_NULL) smoother_columns(L,i,L.ny,L.ny+3);
    }
}

//  the numbers of level l+1 from those of level l: reefmg_core::coarsen_t for this operator
void reefmg_planes::coarsen(int l)
{
    const level &F=lev[l];
    level &C=lev[l+1];
    const size_t fn=F.cn2,cnn=C.cn2;
    std::fill(C.cold.begin(),C.cold.end(),0.0);
    static const int av[6]={t0,g,d,q,a,b};
    for(int I=0;I<C.nx;++I)
    for(int J=0;J<C.ny;++J)
    {
        double vol=0,sum[6]={0},ex=0,ex0=0,fa[8]={0},wd[4]={0};
        const int ih=std::min(C.rx*I+C.rx-1,F.nx-1),jh=std::min(C.ry*J+C.ry-1,F.ny-1);
        for(int i=C.rx*I;i<=ih;++i)
        for(int j=C.ry*J;j<=jh;++j)
        {
            const double *x=F.cold.data()+size_t(i+H)*F.nr+j+H;
            if(x[p0*fn]==0.0) continue;
            const double hx=F.hx[i+1],hy=F.hy[j+1],v=hx*hy;
            vol+=v;
            for(int m=0;m<6;++m) sum[m]+=x[av[m]*fn]*v;
            ex +=(x[h*fn]+x[cn*fn]+x[cs*fn]+x[cw*fn]+x[ce*fn])*v;
            ex0+=(x[p0*fn]+x[n0*fn]+x[s0*fn]+x[w0*fn]+x[e0*fn]+x[t0*fn])*v;
            if(i==ih)     {const double z=0.5*(hx+F.hx[i+2])*hx*hy; fa[0]-=x[cn*fn]*z; fa[4]-=x[n0*fn]*z; wd[0]+=hy;}
            if(i==C.rx*I) {const double z=0.5*(hx+F.hx[i  ])*hx*hy; fa[1]-=x[cs*fn]*z; fa[5]-=x[s0*fn]*z; wd[1]+=hy;}
            if(j==jh)     {const double z=0.5*(hy+F.hy[j+2])*hy*hx; fa[2]-=x[cw*fn]*z; fa[6]-=x[w0*fn]*z; wd[2]+=hx;}
            if(j==C.ry*J) {const double z=0.5*(hy+F.hy[j  ])*hy*hx; fa[3]-=x[ce*fn]*z; fa[7]-=x[e0*fn]*z; wd[3]+=hx;}
        }
        if(vol==0.0) continue;
        double *y=C.cold.data()+size_t(I+H)*C.nr+J+H;
        const double HX=C.hx[I+1],HY=C.hy[J+1];
        const double dd[4]={0.5*(HX+C.hx[I+2])*HX,0.5*(HX+C.hx[I])*HX,0.5*(HY+C.hy[J+2])*HY,0.5*(HY+C.hy[J])*HY};
        double sh=0,sh0=0;
        for(int m=0;m<4;++m)
        {
            const double z=wd[m]>0?-(fa[m]/wd[m])/dd[m]:0.0,zb=wd[m]>0?-(fa[m+4]/wd[m])/dd[m]:0.0;
            y[(cn+m)*cnn]=z; y[(n0+m)*cnn]=zb; sh+=z; sh0+=zb;
        }
        for(int m=0;m<6;++m) y[av[m]*cnn]=sum[m]/vol;
        y[h*cnn]=ex/vol-sh;
        y[p0*cnn]=ex0/vol-sh0-y[t0*cnn];
    }
}

void reefmg_planes::begin(bool all)
{
    full = all || nsolve<8 || nsolve<nsafe || (nsolve+1)%32==0;
    if(!full && cbuf.empty()) cbuf.assign(size_t(NC)*lev[0].nr,0.0);
}

//  the numbers of plane i stand in the row buffer (begin): into the arrays what the halo exchange reads
void reefmg_planes::keep_edges(int i)
{
    level &L=lev[0];
    const int nr=L.nr;
    const bool all=i<3||i>=L.nx-3;
    for(int m=0;m<NC;++m)
    {
        const double *x=&cbuf[size_t(m)*nr];
        double *y=&L.cold[size_t(m)*L.cn2+size_t(i+H)*nr];
        if(all) std::memcpy(y+H,x+H,size_t(L.ny)*sizeof(double));
        else
        {
            for(int j=H;j<H+3;++j) y[j]=x[j];
            for(int j=H+L.ny-3;j<H+L.ny;++j) y[j]=x[j];
        }
    }
}

void reefmg_planes::prepare(bool coarse)
{
    tick t(t_prep);
    const int n=coarse?int(lev.size()):1;
    for(int l=0;l<n;++l)
    {
        level &L=lev[l];
        if(l>0)
        {
            coarsen(l-1);
            for(int i=0;i<L.nx;++i) smoother_columns(L,i,0,L.ny);
        }
        halo_columns(L);
        smoother_halo(L);
    }
    if(coarse&&co!=nullptr)
    gather_columns();
}

//  f of the next level, plane I: the mean of the residual of its fine columns, r[m]: red of fine plane rx I + m
void reefmg_planes::restrict_plane(int l, int I, const float *const *r)
{
    const level &F=lev[l];
    level &C=lev[l+1];
    const int nz=F.nz,cny=C.ny,cr=C.nr;
    if(cnat.size()<size_t(cr)+VL) cnat.resize(cr+VL);
    const int np=(C.rx==2&&2*I+1<F.nx)?2:1;
    //  the finest level: the correction 1.15 times (measured: a third of the residual after four cycles)
    const float w=(l==0&&!inner?1.15f:1.0f)/float(np*C.ry);
    float *RST o=cnat.data();
    for(int k=0;k<nz;++k)
    {
        if(C.ry==2&&np==2)
        {
            //  j = 2J or 2J+1: entry jj = (j+H-sh)/2 = J + H/2 for sh 0 (j even), J + H/2 for sh 1 (j odd)
            const float *RST x=r[0]+long(k)*F.nj+H/2,*RST y=r[1]+long(k)*F.nj+H/2;
            for(int J=0;J<cny;++J) o[J+H]=(x[J]+y[J])*w;
        }
        else
        {
            for(int J=0;J<cny;++J) o[J+H]=0.0f;
            for(int m=0;m<np;++m)
            {
                const float *x=r[m]+long(k)*F.nj;
                const int sh=F.sh(C.rx*I+m,0);
                for(int j=(H+sh)&1;j<F.ny;j+=2) o[j/C.ry+H]+=x[(j+H-sh)/2];
            }
            for(int J=0;J<cny;++J) o[J+H]*=w;
        }
        if(C.ry==2&&(F.ny&1))
        {
            //  a single row in the last cell; with the fast loop above it took an entry beyond the block
            float v=0.0f;
            for(int m=0;m<np;++m)
            {
                const int sh=F.sh(C.rx*I+m,0),j=F.ny-1;
                if(((j+H-sh)&1)==0) v+=r[m][long(k)*F.nj+(j+H-sh)/2];
            }
            o[cny-1+H]=v*w*float(C.ry);
        }
        for(int c=0;c<2;++c)
        {
            const int sh=C.sh(I,c),n=(cny+H-sh+1)/2;
            float *RST f=&C.f[C.pc(I,c)+long(k)*C.nj];
            const float *RST x=o+sh;
            for(int jj=(H-sh+1)/2;jj<n;++jj) f[jj]=x[2*jj];
        }
    }
}

//  natural rows of plane I of the solution of a level (halo three deep); beyond a wall the value of the wall column
void reefmg_planes::natural_plane(const level &C, int I, float *o) const
{
    const int cr=C.nr;
    const int c0=C.sh(I,0);                                        // the colour of the entries 0, 2, ..
    const float *v=&C.u[C.pc(I,c0)],*w=&C.u[C.pc(I,1-c0)];
    for(int k=0;k<C.nz;++k) weave(o+long(k)*cr,v+long(k)*C.nj,w+long(k)*C.nj,cr);
    for(int k=0;k<C.nz;++k)
    {
        float *x=o+long(k)*cr;
        if(nby0==MPI_PROC_NULL) for(int m=0;m<H;++m) x[m]=x[H];
        if(nby1==MPI_PROC_NULL) for(int m=0;m<H;++m) x[H+C.ny+m]=x[H+C.ny-1];
    }
}

//  the red columns of fine plane i: bilinear in x and y from the natural rows w0 (the plane of its coarse cell) and w1
void reefmg_planes::prolong_red(const level &F, const level &C, int i, const float *w0, const float *w1, bool add, float *u) const
{
    const int cr=C.nr,sh=F.sh(i,0),n=(F.nr-sh+1)/2;
    //  bilinear: 0.75 and 0.25; the finest level 0.8 and 0.2 (measured: a few per cent off the residual)
    const float pw=add?0.75f:0.8f,qw=1.0f-pw,wx=C.rx==2?pw:1.0f,vx=1.0f-wx;
    alignas(64) float w[4096];
    for(int k=0;k<F.nz;++k)
    {
        const float *RST c0=w0+long(k)*cr,*RST c1=w1+long(k)*cr;
        float *RST x=u+long(k)*F.nj;
        for(int J=0;J<cr;++J) w[J]=wx*c0[J]+vx*c1[J];
        if(C.ry==2)
        {
            //  j + H = 2 jj + sh: the coarse cell is entry jj + H/2; the second one the one before (sh 0) or after it
            const float *RST y=w+H/2,*RST z=w+H/2+(sh==0?-1:1);
            if(add) for(int jj=0;jj<n;++jj) x[jj]+=pw*y[jj]+qw*z[jj];
            else    for(int jj=0;jj<n;++jj) x[jj] =pw*y[jj]+qw*z[jj];
        }
        else
        {
            const float *RST y=w+sh;
            if(add) for(int jj=0;jj<n;++jj) x[jj]+=y[2*jj];
            else    for(int jj=0;jj<n;++jj) x[jj] =y[2*jj];
        }
        //  the halo next to a block of odd size
        if(!F.regj)
        for(int j=-3;j<F.ny+3;++j)
        {
            if(j==0) j=F.ny;
            if(((j+H-sh)&1)!=0) continue;
            const int jj=(j+H-sh)/2,o=j+64*C.ry,cj=o/C.ry-64,cb=C.ry==2?((o&1)==0?cj-1:cj+1):cj;
            const float was=C.ry==2?pw*w[cj+H]+qw*w[cb+H]:w[cj+H];
            const float is =C.ry==2?pw*w[F.cj[j+H]+H]+qw*w[F.cb[j+H]+H]:w[F.cj[j+H]+H];
            if(add) x[jj]+=is-was; else x[jj]=is;
        }
    }
}

//  the coarsest level of several ranks. It has a few columns per rank, but where the water is deep against its cells
//  the long waves need it solved: every rank gets all of it and does a V-cycle of its own
void reefmg_planes::gather_setup(int npy, int cx, int cy)
{
    const level &L=lev.back();
    int np,me;
    MPI_Comm_size(comm,&np);
    MPI_Comm_rank(comm,&me);

    std::vector<int> all(size_t(np)*4);
    const int my[4]={cx,cy,L.nx,L.ny};
    MPI_Allgather(my,4,MPI_INT,all.data(),4,MPI_INT,comm);
    const int npx=np/npy;
    std::vector<int> wx(npx+1,0),wy(npy+1,0);
    for(int r=0;r<np;++r) {wx[all[4*r]+1]=all[4*r+2]; wy[all[4*r+1]+1]=all[4*r+3];}
    for(int c=0;c<npx;++c) wx[c+1]+=wx[c];
    for(int c=0;c<npy;++c) wy[c+1]+=wy[c];
    blk.resize(np); cnt.resize(np); dsp.resize(np);
    int n=0;
    for(int r=0;r<np;++r)
    {
        blk[r]={wx[all[4*r]],wy[all[4*r+1]],all[4*r+2],all[4*r+3]};
        cnt[r]=blk[r].nx*blk[r].ny;
        dsp[r]=n;
        n+=cnt[r];
    }
    const int gx=wx[npx],gy=wy[npy];

    //  the widths
    std::vector<double> w(size_t(gx+2+gy+2),0.0);
    for(int i=0;i<L.nx;++i) w[blk[me].i0+i+1]=L.hx[i+1]/double(npy);
    for(int j=0;j<L.ny;++j) w[gx+2+blk[me].j0+j+1]=L.hy[j+1]/double(npx);
    MPI_Allreduce(MPI_IN_PLACE,w.data(),int(w.size()),MPI_DOUBLE,MPI_SUM,comm);
    double *hx=w.data(),*hy=hx+gx+2;
    hx[0]=hx[1]; hx[gx+1]=hx[gx]; hy[0]=hy[1]; hy[gy+1]=hy[gy];

    co = new reefmg_planes;
    co->inner=true;
    if(!co->setup(MPI_COMM_SELF,gx,gy,L.nz,hx,hy)) {delete co; co=nullptr; return;}
    gs.resize(size_t(cnt[me])*L.nz);
    gr.resize(size_t(n)*L.nz);
}

void reefmg_planes::gather_columns()
{
    const level &L=lev.back();
    level &G=co->lev[0];
    const int np=int(blk.size());
    std::vector<double> a(size_t(L.nx)*L.ny*NC),b_(size_t(dsp[np-1]+cnt[np-1])*NC);
    size_t n=0;
    for(int i=0;i<L.nx;++i)
    for(int j=0;j<L.ny;++j)
    for(int m=0;m<NC;++m) a[n++]=L.cold[size_t(m)*L.cn2+size_t(i+H)*L.nr+j+H];
    std::vector<int> c(cnt),e(dsp);
    for(int r=0;r<np;++r) {c[r]*=NC; e[r]*=NC;}
    MPI_Allgatherv(a.data(),int(a.size()),MPI_DOUBLE,b_.data(),c.data(),e.data(),MPI_DOUBLE,comm);
    for(int r=0;r<np;++r)
    {
        const double *x=&b_[size_t(e[r])];
        for(int i=0;i<blk[r].nx;++i)
        for(int j=0;j<blk[r].ny;++j)
        for(int m=0;m<NC;++m) G.cold[size_t(m)*G.cn2+size_t(blk[r].i0+i+H)*G.nr+blk[r].j0+j+H]=*x++;
    }
    co->ls=ls; co->lA=lA; co->lB=lB; co->lC=lC; co->fl=fl;
    for(int i=0;i<G.nx;++i) co->plane_ready(i);
    co->prepare(true);
}

void reefmg_planes::gather_solve()
{
    level &L=lev.back(),&G=co->lev[0];
    const int nz=L.nz,np=int(blk.size());
    int me;
    MPI_Comm_rank(comm,&me);
    size_t n=0;
    for(int i=0;i<L.nx;++i)
    for(int j=0;j<L.ny;++j)
    {
        const int c=(i+j+L.par)&1;
        const float *f=&L.f[L.pc(i,c)+(j+H-L.sh(i,c))/2];
        for(int k=0;k<nz;++k) gs[n++]=f[long(k)*L.nj];
    }
    std::vector<int> &c_=gc,&e=gd;
    if(c_.empty()) {c_=cnt; e=dsp; for(int r=0;r<np;++r) {c_[r]*=nz; e[r]*=nz;}}
    {
        tick t(t_halo);
        MPI_Allgatherv(gs.data(),int(n),MPI_FLOAT,gr.data(),c_.data(),e.data(),MPI_FLOAT,comm);
    }
    for(int r=0;r<np;++r)
    {
        const float *x=&gr[size_t(e[r])];
        for(int i=blk[r].i0;i<blk[r].i0+blk[r].nx;++i)
        for(int j=blk[r].j0;j<blk[r].j0+blk[r].ny;++j)
        {
            const int c=(i+j)&1;
            float *f=&G.f[G.pc(i,c)+(j+H-G.sh(i,c))/2];
            for(int k=0;k<nz;++k) f[long(k)*G.nj]=*x++;
        }
    }
    co->cycle(0);
    //  the block of this rank with three halo columns
    for(int i=-3;i<L.nx+3;++i)
    for(int j=-3;j<L.ny+3;++j)
    {
        const int gi=blk[me].i0+i,gj=blk[me].j0+j;
        const int cl=(i+j+L.par+4)&1;
        float *u=&L.u[L.pc(i,cl)+(j+H-L.sh(i,cl))/2];
        if(gi<0||gi>=G.nx||gj<0||gj>=G.ny) {for(int k=0;k<nz;++k) u[long(k)*L.nj]=0.0f; continue;}
        const int c=(gi+gj)&1;
        const float *x=&G.u[G.pc(gi,c)+(gj+H-G.sh(gi,c))/2];
        for(int k=0;k<nz;++k) u[long(k)*L.nj]=x[long(k)*G.nj];
    }
}

//  the coarsest level: red-black sweeps, symmetric
void reefmg_planes::sweeps(level &L, int ns)
{
    float *u=L.u.data();
    const float *f=L.f.data();
    const long s2=2*L.pl;
    std::fill(L.u.begin(),L.u.end(),0.0f);
    halo(L,L.f.data(),s2,0,2,3);
    for(int s=0;s<2*ns;++s)
    {
        if(s>0) halo(L,u,s2,0,2,3);
        const int c0=s<ns?0:1;
        for(int m=0;m<2;++m)
        {
            const int c=m==0?c0:1-c0,e=m==0?1:0;
            for(int i=-e;i<L.nx+e;++i)
            solve_strip<true,true,false>(mk(L,i,c,u+L.pc(i+1,1-c),u+L.pc(i-1,1-c),u+L.pc(i,1-c)),f+L.pc(i,c),u+L.pc(i,c),nullptr);
        }
    }
    halo(L,u,s2,0,2,3);
}

//  a V-cycle for f of level l >= 1, u from zero
void reefmg_planes::cycle(int l)
{
    level &L=lev[l];
    if(l==int(lev.size())-1)
    {
        if(co!=nullptr) gather_solve();
        else sweeps(L,ncoarse);
        return;
    }
    level &C=lev[l+1];
    const int nx=L.nx;
    const long pl=L.pl;
    float *u=L.u.data();
    const float *f=L.f.data();

    halo(L,L.f.data(),2*pl,0,2,2);

    //  down: red, black, the residual of red, a plane apart
    std::vector<float> rr(size_t(2)*pl+VL);
    const float *rp[2]={rr.data(),rr.data()+pl};
    for(int t=-2;t<nx+2;++t)
    {
        solve_strip<true,false,false>(mk(L,t,0,u,u,u+1),f+L.pc(t,0),u+L.pc(t,0),nullptr);
        const int i=t-1;
        if(i>=-1&&i<=nx)
        solve_strip<true,true,false>(mk(L,i,1,u+L.pc(i+1,0),u+L.pc(i-1,0),u+L.pc(i,0)),f+L.pc(i,1),u+L.pc(i,1),nullptr);
        const int j=t-2;
        if(j>=0&&j<nx)
        {
            const int m=C.rx==2?(j&1):0;
            couple_strip<false,true>(mk(L,j,0,u+L.pc(j+1,1),u+L.pc(j-1,1),u+L.pc(j,1)),rr.data()+m*pl);
            if(m==C.rx-1||j==nx-1) restrict_plane(l,j/C.rx,rp);
        }
    }

    cycle(l+1);

    //  up: the correction on red, black, red
    const size_t cp=size_t(C.nz)*C.nr;
    std::vector<float> nat(4*cp);
    int have[4]={-99,-99,-99,-99};
    auto plane=[&](int I)
    {
        float *o=nat.data()+size_t((I+4)&3)*cp;
        if(have[(I+4)&3]!=I) {natural_plane(C,I,o); have[(I+4)&3]=I;}
        return (const float*)o;
    };
    for(int t=-2;t<nx+2;++t)
    {
        const float *w0=plane(L.ci[t+H]),*w1=plane(L.ca[t+H]);
        prolong_red(L,C,t,w0,w1,true,u+L.pc(t,0));
        const int i=t-1;
        if(i>=-1&&i<=nx)
        solve_strip<true,true,false>(mk(L,i,1,u+L.pc(i+1,0),u+L.pc(i-1,0),u+L.pc(i,0)),f+L.pc(i,1),u+L.pc(i,1),nullptr);
        const int j=t-2;
        if(j>=0&&j<nx)
        solve_strip<true,true,false>(mk(L,j,0,u+L.pc(j+1,1),u+L.pc(j-1,1),u+L.pc(j,1)),f+L.pc(j,0),u+L.pc(j,0),nullptr);
    }
    //  the finest level interpolates three columns deep: next to a block of odd size from the third coarse one
    halo(L,u,2*pl,0,2,l==1?3:2);
}

void reefmg_planes::set_residual(int i, const double *r)
{
    const level &L=lev[0];
    for(int c=0;c<2;++c)
    {
        const int sh=L.sh(i,c),j0=(H-sh+1)/2,n=(L.ny+H-sh+1)/2;
        float *RST x=&rf[L.pc(i,c)];
        for(int k=0;k<L.nz;++k)
        {
            const double *RST y=r+long(k)*L.nr+sh;
            float *RST xk=x+long(k)*L.nj;
            for(int jj=j0;jj<n;++jj) xk[jj]=float(y[2*jj]);
        }
    }
}

//  sums over the entries j0 .. j1-1 of every row: <x,y_m>, m < M
template<int M>
static inline void dots(const float *RST x, const float *const *y, int nz, long nj, int j0, int j1, double *s)
{
    for(int k=0;k<nz;++k)
    {
        const long o=long(k)*nj;
        vfl acc[M][2];
        for(int m=0;m<M;++m) acc[m][0]=acc[m][1]=vfl{};
        float tail[M]={0.0f};
        int jj=j0;
        for(;jj+2*VL<=j1;jj+=2*VL)
        {
            const vfl a=ld(x+o+jj),b=ld(x+o+jj+VL);
            for(int m=0;m<M;++m) {acc[m][0]+=a*ld(y[m]+o+jj); acc[m][1]+=b*ld(y[m]+o+jj+VL);}
        }
        for(;jj<j1;++jj) for(int m=0;m<M;++m) tail[m]+=x[o+jj]*y[m][o+jj];
        for(int m=0;m<M;++m)
        {
            const vfl v=acc[m][0]+acc[m][1];
            float t=tail[m];
            for(int e=0;e<VL;++e) t+=v[e];
            s[m]+=double(t);
        }
    }
}

int reefmg_planes::solve(double rtarget, int maxcyc, double &rnorm, const std::function<void(int,const float*)> &add)
{
    level &L=lev[0];
    const int nx=L.nx,ny=L.ny,nz=L.nz,nr=L.nr;
    const long pl=L.pl,nj=L.nj;
    const bool coarse=lev.size()>1;
    const int MK=10;
    int it=0;
    ++nsolve;

    //  planes in the cache: black of the down pass, red and black of the up pass and of the correction. From VL: the
    //  smoother reads one entry before a row
    if(roll.size()!=size_t(18)*pl+3*VL) roll.assign(size_t(18)*pl+3*VL,0.0f);
    float *const rollA=roll.data()+VL,*const rollB=rollA+8*pl,*const rr=rollA+16*pl;
    auto RA=[&](int i){return rollA+size_t((i+8)&7)*pl;};
    auto RB=[&](int i){return rollB+size_t((i+8)&7)*pl;};
    const float *rp[2]={rr,rr+pl};
    std::vector<float> &nat=natb;
    auto BP=[&](int i){return long(i+H)*pl;};
    auto J0=[&](int i,int c){return (H-L.sh(i,c)+1)/2;};
    auto J1=[&](int i,int c){return (ny+H-L.sh(i,c)+1)/2;};

    for(int stage=0;stage<8;++stage)
    {
        if(rnorm<=rtarget||it>=maxcyc) break;

        double hh[MK+1]={0},al[MK+1]={0},cc=0,cco=0,r2=0;
        int m=0;
        tick tc(t_cyc);
        halo(L,rf.data(),2*pl,0,2,3);

        for(;;)
        {
            //  ------------------------------------------------------------------ down
            //  m = 0: the red residual by a column solve and what it leaves in black; m > 0: the residual after the last
            //  iteration. Then black solved and the residual of red restricted
            float *cm=m>0?Cv[(m-1)&1].data():nullptr;
            const float *cp=m>1?Cv[m&1].data():nullptr;
            const float am=m>0?float(al[m-1]):0.0f,hm=m>1?float(hh[m-1]):0.0f;
            double rs=0.0;
            for(int t=-3;t<nx+3;++t)
            {
                int i=t;
                if(m==0)
                {
                    solve_strip<true,false,false>(mk(L,t,0,rollA,rollA,rollA+1),&rf[L.pc(t,0)],RA(t),nullptr);
                    i=t-1;
                    if(i>=-2&&i<=nx+1)
                    {
                        float *w=&rb[BP(i)];
                        std::memcpy(w,&rf[L.pc(i,1)],size_t(pl)*sizeof(float));
                        couple_strip<true,true>(mk(L,i,1,RA(i+1),RA(i-1),RA(i)),w);
                    }
                }
                else
                if(i>=-2&&i<=nx+1)
                {
                    float *RST r=&rb[BP(i)];
                    float *RST c=cm+BP(i);
                    if(cp) {const float *RST o=cp+BP(i); for(long e=0;e<pl;++e) {const float v=c[e]-hm*o[e]; c[e]=v; r[e]-=am*v;}}
                    else   for(long e=0;e<pl;++e) r[e]-=am*c[e];
                }
                if(i>=0&&i<nx) {const float *y[1]={&rb[BP(i)]}; dots<1>(y[0],y,nz,nj,J0(i,1),J1(i,1),&rs);}
                if(!coarse) continue;
                if(i>=-1&&i<=nx)
                solve_strip<true,false,false>(mk(L,i,1,rollB,rollB,rollB+1),&rb[BP(i)],RB(i),nullptr);
                const int j=i-1;
                if(j>=0&&j<nx)
                {
                    const level &C=lev[1];
                    const int e=C.rx==2?(j&1):0;
                    couple_strip<false,true>(mk(L,j,0,RB(j+1),RB(j-1),RB(j)),rr+e*pl);
                    if(e==C.rx-1||j==nx-1) restrict_plane(0,j/C.rx,rp);
                }
            }

            if(coarse) {tick t2(t_coarse); cycle(1);}

            //  ------------------------------------------------------------------ up
            //  the direction is kept on black only: red follows from it (below)
            if(int(Z.size())<=m) Z.emplace_back(size_t(nx+2*H)*pl+2*VL,0.0f);
            float *z=Z[m].data()+VL;
            float *c=Cv[m&1].data();
            const float *co=m>0?Cv[(m-1)&1].data():nullptr;
            double s[4]={0,0,0,0};
            {
            const level *C=coarse?&lev[1]:nullptr;
            const size_t cpl=coarse?size_t(nz)*C->nr:0;
            if(coarse&&nat.size()<4*cpl) nat.resize(4*cpl);
            int have[4]={-99,-99,-99,-99};
            auto plane=[&](int I)
            {
                float *o=nat.data()+size_t((I+4)&3)*cpl;
                if(have[(I+4)&3]!=I) {natural_plane(*C,I,o); have[(I+4)&3]=I;}
                return (const float*)o;
            };
            for(int t=-3;t<nx+3;++t)
            {
                if(coarse) {const float *w0=plane(L.ci[t+H]),*w1=plane(L.ca[t+H]); prolong_red(L,*C,t,w0,w1,false,RA(t));}
                else std::memset(RA(t),0,size_t(pl)*sizeof(float));
                const int i=t-1;
                if(i>=-2&&i<=nx+1)
                solve_strip<true,true,true>(mk(L,i,1,RA(i+1),RA(i-1),RA(i)),&rb[BP(i)],z+BP(i),c+BP(i));
                const int j=t-2;
                if(j>=-1&&j<=nx)
                solve_strip<false,true,false>(mk(L,j,0,z+BP(j+1),z+BP(j-1),z+BP(j)),nullptr,RA(j),nullptr);
                const int k=t-3;
                if(k>=0&&k<nx)
                {
                    couple_strip<true,false>(mk(L,k,1,RA(k+1),RA(k-1),RA(k)),c+BP(k));
                    const float *y[3]={c+BP(k),&rb[BP(k)],co?co+BP(k):nullptr};
                    if(co) dots<3>(y[0],y,nz,nj,J0(k,1),J1(k,1),s);
                    else   dots<2>(y[0],y,nz,nj,J0(k,1),J1(k,1),s);
                }
            }
            }
            ++it;
            //  |r|^2 before this step is summed with the others; after it r^2 - alpha^2 c^2, one step of the recurrence
            s[3]=rs;
            {tick t3(t_red); MPI_Allreduce(MPI_IN_PLACE,s,4,MPI_DOUBLE,MPI_SUM,comm);}
            r2=s[3];

            hh[m]=m>0&&cco>0.0?s[2]/cco:0.0;
            cc=s[0]-hh[m]*s[2];
            if(!(cc>0.0)) {al[m]=0.0; ++m; break;}
            al[m]=s[1]/cc;
            r2=std::max(0.0,r2-al[m]*al[m]*cc);
            cco=cc;
            if(verbose) printf("  it %d  r %.3e  alpha %.3f\n",it,sqrt(r2),al[m]);
            ++m;

            //  the limit of single precision: about 1e-5 of the residual that the stage started from
            if(!(sqrt(r2)>0.9*rtarget)||m>=MK||it>=maxcyc||!(sqrt(r2)>3.0e-5*rnorm)) break;
            halo(L,c,pl,1,2,2);
        }

        //  the correction of this stage: black d = sum y_m z_m, two deep in the halo; red by its column solves for the
        //  residual that the stage started from (its rows are satisfied after every iteration), one deep
        tick tl(t_last);
        double y[MK+1];
        for(int j=m-1;j>=0;--j) y[j]=al[j]-(j+1<m?hh[j+1]*y[j+1]:0.0);

        auto black=[&](int i)
        {
            float *RST o=RB(i);
            const long q0=BP(i);
            const float *RST v=Z[0].data()+VL+q0;
            const float a0=float(y[0]);
            if(m==1)      for(long q=0;q<pl;++q) o[q]=a0*v[q];
            else
            {
                const float *RST w=Z[1].data()+VL+q0;
                const float a1=float(y[1]);
                if(m==2)  for(long q=0;q<pl;++q) o[q]=a0*v[q]+a1*w[q];
                else
                {
                    const float *RST x=Z[2].data()+VL+q0;
                    const float a2=float(y[2]);
                    if(m==3) for(long q=0;q<pl;++q) o[q]=a0*v[q]+a1*w[q]+a2*x[q];
                    else
                    {
                        const float *RST u=Z[3].data()+VL+q0;
                        const float a3=float(y[3]);
                        for(long q=0;q<pl;++q) o[q]=a0*v[q]+a1*w[q]+a2*x[q]+a3*u[q];
                        for(int j=4;j<m;++j) {const float *RST e=Z[j].data()+VL+q0; const float aj=float(y[j]); for(long q=0;q<pl;++q) o[q]+=aj*e[q];}
                    }
                }
            }
        };
        const size_t np=size_t(nz)*nr;
        if(natc.size()!=3*np) natc.assign(3*np,0.0f);
        auto at=[&](int i){return natc.data()+size_t((i+3)%3)*np;};
        //  plane i, after black(i+1)
        auto plane=[&](int i)
        {
            solve_strip<true,true,false>(mk(L,i,0,RB(i+1),RB(i-1),RB(i)),&rf[L.pc(i,0)],RA(i),nullptr);
            float *o=at(i);
            const int c=L.sh(i,0);                                 // the colour of the entries 0, 2, ..
            const float *v=c==0?RA(i):RB(i),*w=c==0?RB(i):RA(i);
            for(int k=0;k<nz;++k) weave(o+long(k)*nr,v+long(k)*nj,w+long(k)*nj,nr);
            add(i,o);
        };

        //  The residual of the recurrence sqrt(r2) is the true one to round-off: their difference relative to the residual
        //  that the stage started from, lim, is measured in the first solves and in every 32nd. Elsewhere, where the
        //  recurrence is well above it, the true one is not formed
        const double rrec=sqrt(r2);
        black(-2); black(-1);
        const bool clear=m<MK && rrec<=rtarget && rrec>20.0*lim*rnorm;
        if(!full && !clear) {nsafe=nsolve+32; return -1;}
        if(clear && (!full || (nsolve>8 && nsolve%32!=0)))
        {
            for(int i=-1;i<=nx;++i) {black(i+1); plane(i);}
            rnorm=rrec;
            break;
        }

        black(0); plane(-1); black(1); plane(0);
        double rr2=0.0;
        std::vector<double> res(np,0.0);
        for(int i=0;i<nx;++i)
        {
            black(i+2); plane(i+1);
            const float *X=at(i),*Xn=at(i+1),*Xs=at(i-1);
            const double *P[NC];
            for(int c=0;c<NC;++c) P[c]=&L.cold[size_t(c)*L.cn2+size_t(i+H)*nr];
#define CF(c) const double *RST c_##c=P[c]
            CF(cn);CF(cs);CF(cw);CF(ce);CF(n0);CF(s0);CF(w0);CF(e0);CF(p0);CF(t0);CF(h);CF(g);CF(d);CF(q);CF(a);CF(b);
#undef CF
            for(int k=0;k<nz;++k)
            {
                const float *RST x=X+long(k)*nr,*RST xn=Xn+long(k)*nr,*RST xs=Xs+long(k)*nr;
                const float *RST xp=k<nz-1?x+nr:x,*RST xm=k>0?x-nr:x;
                double *RST ro=&res[size_t(k)*nr];
                for(int c=0;c<2;++c)
                {
                    const int sh=L.sh(i,c),n=(nr-sh+1)/2;
                    const float *RST v=&rf[L.pc(i,c)+long(k)*nj];
                    for(int jj=0;jj<n;++jj) ro[2*jj+sh]=v[jj];
                }
                if(k==0)
                for(int j=H;j<H+ny;++j)
                ro[j]-=c_p0[j]*x[j]+c_n0[j]*xn[j]+c_s0[j]*xs[j]+c_w0[j]*x[j+1]+c_e0[j]*x[j-1]+c_t0[j]*xp[j];
                else
                {
                    const double s=ls[k],A=lA[k],B=lB[k],C=lC[k],tp=k<nz-1?1.0:0.0;
                    for(int j=H;j<H+ny;++j)
                    {
                        const double x0=x[j],xu=tp*xp[j],xd=xm[j];
                        const double s2=c_g[j]+s*(c_d[j]+s*c_q[j]),sx=c_a[j]+s*c_b[j];
                        ro[j]-=c_h[j]*x0+(c_cn[j]*xn[j]+c_cs[j]*xs[j])+(c_cw[j]*x[j+1]+c_ce[j]*x[j-1])
                              +s2*(A*(x0-xu)+B*(x0-xd))-sx*C*(xu-xd);
                    }
                }
                double sm=0.0;
                for(int j=H;j<H+ny;++j) sm+=ro[j]*ro[j];
                rr2+=sm;
            }
            set_residual(i,res.data());
        }
        MPI_Allreduce(MPI_IN_PLACE,&rr2,1,MPI_DOUBLE,MPI_SUM,comm);
        const double was=rnorm;
        rnorm=sqrt(rr2);
        lim=std::max(lim,fabs(rnorm-rrec)/was);
        if(verbose) printf(" stage %d: %d cycles, true residual %.3e\n",stage,it,rnorm);
        if(!(rnorm<0.5*was)) break;                            // no progress, or not a number
    }
    return it;
}

long reefmg_planes::memory_bytes() const
{
    size_t n=(rf.size()+rb.size()+roll.size()+Cv[0].size()+Cv[1].size()+sbuf.size()+rbuf.size())*4+dbuf.size()*8;
    for(const auto &v:Z) n+=v.size()*4;
    for(const level &L:lev) n+=(L.u.size()+L.f.size()+L.ti.size()+L.col.size())*4+L.cold.size()*8;
    return long(n);
}
