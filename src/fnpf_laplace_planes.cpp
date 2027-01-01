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

#include"fnpf_laplace_planes.h"
#include<mpi.h>
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"slice4.h"
#include"fnpf_sz_weights.h"
#include"fnpf_fsf_rows.h"
#include"solver_print.h"
#include"fnpf_prof.h"
#include<cstring>

#define RST __restrict__

typedef double vd2 __attribute__((vector_size(16),aligned(8),may_alias));

//  sum of x^2 in eight partial sums
static inline double square(const double *RST x, int n)
{
    vd2 a=vd2{},b=vd2{},c=vd2{},d=vd2{};
    int j=0;
    for(;j+8<=n;j+=8)
    {
        const vd2 p=*(const vd2*)(x+j),q=*(const vd2*)(x+j+2),r=*(const vd2*)(x+j+4),s=*(const vd2*)(x+j+6);
        a+=p*p; b+=q*q; c+=r*r; d+=s*s;
    }
    a+=b; c+=d; a+=c;
    double e=a[0]+a[1];
    for(;j<n;++j) e+=x[j]*x[j];
    return e;
}

bool fnpf_laplace_planes::possible(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    int bad=0;
    if(p->N10!=1 || p->N12!=0 || p->N14!=32 || p->N13>0 || p->N15==1 || p->N27>0 || p->N28>0 || p->N60>0) bad=1;
    //  N 16 0 and 1 (1: the V-cycles of the stored rows on the Metal GPU where that pays, here all on the cores)
    if(p->N16>1)                                                                       bad=1;
    if(p->A310!=3)                                                                     bad=1;
    if(p->A328!=0 || p->A324>0 || p->A320!=1 || p->A311==3 || p->j_dir==0)             bad=1;
    if(p->knoz<2 || p->knoz>60)                                                        bad=1;
    if(p->X10>0 || p->G1>0 || p->amr_patch!=0 || p->B98>2 || p->B99>2 || p->A380>0)    bad=1;
    if(p->periodic1>0 || p->periodic2>0 || p->periodic3>0 || p->sigx!=nullptr)         bad=1;
    if(c->colmask!=nullptr)                                                            bad=1;
    //  shells on the water (fdm_fnpf::lidp): the step is iterated with them, from start values that do not depend on the
    //  iteration
    if(c->lidp!=nullptr || c->lidw!=nullptr)                                           bad=1;
    //  narrow blocks: the halo of four columns and the short rows cost more than the stored rows
    if(p->knoy<12 || p->knox<8)                                                        bad=1;
    if(p->mpi_size>1)
    {
        int dim=0;
        MPI_Cartdim_get(pgc->cart(),&dim);
        int ds[3]={1,1,1},per[3],crd[3];
        MPI_Cart_get(pgc->cart(),dim,ds,per,crd);
        if(dim>2 && ds[2]>1)                                                           bad=1;
    }

    //  every cell of the box is water, its sides are walls or neighbour ranks
    int i,j,k;
    for(i=0;i<p->knox && bad==0;++i)
    for(j=0;j<p->knoy && bad==0;++j)
    for(k=0;k<p->knoz;++k)
    if(p->flag4[IJK]<=0 || p->flag7[FIJK]<=0
       || ((p->flag7[FIm1JK]<0) && i>0) || ((p->flag7[FIp1JK]<0) && i<p->knox-1)
       || ((p->flag7[FIJm1K]<0) && j>0) || ((p->flag7[FIJp1K]<0) && j<p->knoy-1))
    {bad=1; break;}

    //  a side is a wall over its whole length
    if(bad==0)
    {
        int a=0,b=0,e=0,d=0;
        for(k=0;k<p->knoz;++k)
        {
            i=0;         for(j=0;j<p->knoy;++j) if(p->flag7[FIm1JK]<0) ++a;
            i=p->knox-1; for(j=0;j<p->knoy;++j) if(p->flag7[FIp1JK]<0) ++b;
            j=0;         for(i=0;i<p->knox;++i) if(p->flag7[FIJm1K]<0) ++e;
            j=p->knoy-1; for(i=0;i<p->knox;++i) if(p->flag7[FIJp1K]<0) ++d;
        }
        if((a!=0 && a!=p->knoy*p->knoz) || (b!=0 && b!=p->knoy*p->knoz) || (e!=0 && e!=p->knox*p->knoz) || (d!=0 && d!=p->knox*p->knoz))
        bad=1;
    }
    return pgc->globalimax(bad)==0 && reefmg_planes::fits(pgc->cart(),p->knox,p->knoy,p->knoz);
}

fnpf_laplace_planes::fnpf_laplace_planes(lexer *p, fdm_fnpf *c, ghostcell *pgc)
    : nx(p->knox),ny(p->knoy),nz(p->knoz),nr(p->knoy+2*H),nw(p->knoy+2),sI(long(p->jmax)*p->kmaxF),sJ(p->kmaxF)
{
    i=j=k=0;
    q0=FIJK;
    s0=IJ;
    rJ=p->jmax;
    wallS = p->flag7[q0-sI]<0;
    wallE = p->flag7[q0-sJ]<0;
    wallN = p->flag7[q0+(nx-1)*sI+sI]<0;
    wallW = p->flag7[q0+(ny-1)*sJ+sJ]<0;

    if(!mg.setup(pgc->cart(),nx,ny,nz,p->DXN+p->marge-1,p->DYN+p->marge-1))
    {
        cout<<"fnpf_laplace_planes: setup"<<endl;
        MPI_Abort(MPI_COMM_WORLD,-2760);
    }

    cart=pgc->cart();
    nbS=nbN=nbE=nbW=MPI_PROC_NULL;
    if(p->mpi_size>1)
    {
        int dim=0;
        MPI_Cartdim_get(cart,&dim);
        MPI_Cart_shift(cart,0,1,&nbS,&nbN);
        if(dim>1) MPI_Cart_shift(cart,1,1,&nbE,&nbW);
    }

    std::vector<double> s(nz),A(nz),B(nz),C(nz);
    for(k=0;k<nz;++k)
    {
        s[k]=p->ZN[KP];
        A[k]=1.0/(p->DZP[KM1]*p->DZN[KP]);
        B[k]=1.0/(p->DZP[KM1]*p->DZN[KM1]);
        C[k]=1.0/(p->DZN[KP]+p->DZN[KM1]);
    }
    mg.layers(s.data(),A.data(),B.data(),C.data());

    lean = (p->A343==0);
    npt = (p->A311==1) ? 3 : (p->A311==6 ? 7 : 5);
    szw = new fnpf_sz_weights(p);
    if(lean)
    {
        rows = new fnpf_fsf_rows(p);
        c->rows = rows;
    }
    gb  = new slice4(p);

    T.assign(size_t(3)*(nz+2)*nr,0.0);
    X.assign(size_t(3)*nz*nr,0.0);
    N.assign(size_t(nz)*nr,0.0);
    R.assign(size_t(nz)*nr,0.0);
    w.assign(size_t(16)*nr,0.0);
    fb.assign(size_t(nx+2)*nr,0.0);

    if(p->mpirank==0)
    cout<<"REEFMG planes: single precision without stored rows, multigrid levels "<<mg.levels()<<endl;
}

fnpf_laplace_planes::~fnpf_laplace_planes()
{
    delete szw;
    delete rows;
    delete gb;
}

//  rows k = -1 .. nz of plane i, j = -1 .. ny
void fnpf_laplace_planes::load(const double *f, int ii, double *Tp) const
{
    const double *RST g=f+q0+ii*sI-1;
    for(int j0=-1;j0<=ny;j0+=8)
    {
        const int m=ny+1-j0<8?ny+1-j0:8;
        for(int kk=0;kk<nz+2;++kk)
        {
            const double *RST x=g+j0*sJ+kk;
            double *RST y=Tp+long(kk)*nr+j0+H;
            if(m==8) for(int e=0;e<8;++e) y[e]=x[e*sJ];
            else     for(int e=0;e<m;++e) y[e]=x[e*sJ];
        }
    }
}

//  the node below the bed of plane i in gb (fnpf_bed_update::bedbc_sig), from Fi at the bed (fb) of the planes i-1 .. i+1
void fnpf_laplace_planes::bed_row(lexer *p, fdm_fnpf *c, int ii)
{
    for(int e=-1;e<2;++e)
    {
        if(wallS && ii+e==-1) std::memcpy(&fb[0],&fb[nr],size_t(nr)*sizeof(double));
        if(wallN && ii+e==nx) std::memcpy(&fb[size_t(nx+1)*nr],&fb[size_t(nx)*nr],size_t(nr)*sizeof(double));
    }
    double *b=&fb[size_t(ii+1)*nr+H];
    if(wallE) b[-1]=b[0];
    if(wallW) b[ny]=b[ny-1];
    const double z0=p->ZN[p->marge],dz=p->DZN[p->marge];
    const double *RST fc=b,*RST fn=b+nr,*RST fs=b-nr;
    const long s=s0+ii*rJ;
    const double *RST WL=c->WL.V+s,*RST bx=c->Bx.V+s,*RST by=c->By.V+s,*RST ex=c->Ex.V+s,*RST ey=c->Ey.V+s,*RST sz=p->sigz+s;
    double *RST g=gb->V+s;
    const double *RST dyp=p->DYP+p->marge;
    const double rx=1.0/(p->DXP[ii+p->marge]+p->DXP[ii-1+p->marge]);
    for(int jj=0;jj<ny;++jj)
    {
        const double W=fabs(WL[jj])>1.0e-20?WL[jj]:1.0e-5;
        const double sx=((1.0-z0)*bx[jj]-z0*ex[jj])/W,sy=((1.0-z0)*by[jj]-z0*ey[jj])/W;
        const double v=bx[jj]*(fn[jj]-fs[jj])*rx+by[jj]*(fc[jj+1]-fc[jj-1])/(dyp[jj]+dyp[jj-1]);
        g[jj]=v/(sz[jj]+bx[jj]*sx+by[jj]*sy)*dz+fc[jj];
    }
}

//  gb of all planes with its halo
void fnpf_laplace_planes::bed_node(lexer *p, fdm_fnpf *c, ghostcell *pgc, const double *f)
{
    if(!fb_ok)
    {
        for(i=-1;i<=nx;++i)
        for(j=-1;j<=ny;++j)
        fb[size_t(i+1)*nr+j+H]=f[q0+i*sI+j*sJ];
        fb_ok=true;
    }
    for(i=0;i<nx;++i)
    bed_row(p,c,i);

    pgc->gcslparax(p,*gb,4);
}

//  the arrays and factors of the start value of this solve: sn arrays sh[] with the factors sc[]; none: Fi itself
void fnpf_laplace_planes::start_form(lexer *p, int s, int kind, double cf)
{
    sn=0;
    used=-1;
    wd=0.0f;
    if(p->A321<1)
    return;

    stage &S=st[s];
    const stage &L=st[nst-1];
    ++S.k;
    const bool f0=(S.n>=2), f1=(L.n>=1 && (kind!=1 || L.n>=2) && kind!=0), f2=(S.n==SVM && dpoly);
    int form=S.form;
    //  the others now and then, more seldom those that are far worse
    for(int a=0;a<3;++a)
    {
        const bool far=S.m[a]>0&&S.m[S.form]>0&&S.lr[a]-S.lr[S.form]>0.3;
        if(S.k%(far?256:32)==8*(a+1)) form=a;
    }
    if(form==2 && !f2) form=0;
    if(form==0 && !f0) form=1;
    if(form==1 && !f1) form=f0?0:-1;

    if(form==0 || form==2)
    {
        const int m=MIN(S.n,SVM);
        for(int a=0;a<m;++a)
        {
            double l=1.0;
            for(int b=0;b<m;++b) if(b!=a) l*=(tnow-S.tt[b])/(S.tt[a]-S.tt[b]);
            sc[a]=l;
            sh[a]=S.h[S.s[a]].data();
        }
        sn=m;
        //  0.75, 1.0: the least start residuals of a wave basin and of a submerged bar
        wd=form==2?(s==0?0.75f:1.0f):0.0f;
    }
    if(form==1)
    {
        const float *fn=L.h[L.s[0]].data();
        if(kind==1)
        {
            const double r=cf*p->dt/(L.tt[0]-L.tt[1]);
            sc[0]=1.0+r; sh[0]=fn;
            sc[1]=-r;    sh[1]=L.h[L.s[1]].data();
        }
        else
        {
            const stage &B=st[s-1];
            sc[0]=kind==2?2.0:0.5;  sh[0]=B.h[B.s[0]].data();
            sc[1]=kind==2?-1.0:0.5; sh[1]=fn;
        }
        sn=2;
    }
    used=form;
}

//  the entries of a kept solution around the block: those of the neighbour rank, zero beyond a wall. The solves do not
//  correct them, and the polynomial of the start value, taken from its own results step after step, would let any
//  difference grow without bound
void fnpf_laplace_planes::halo(std::vector<float> &G)
{
    const int np=nz*nw,ncol=(nx+2)*nz;
    MPI_Status st_;
    float *g=G.data();
    if(wallS) std::fill(g,g+np,0.0f);
    if(wallN) std::fill(g+size_t(nx+1)*np,g+size_t(nx+2)*np,0.0f);
    if(nbS!=MPI_PROC_NULL||nbN!=MPI_PROC_NULL)
    {
        MPI_Sendrecv(g+np,np,MPI_FLOAT,nbS,61,g+size_t(nx+1)*np,np,MPI_FLOAT,nbN,61,cart,&st_);
        MPI_Sendrecv(g+size_t(nx)*np,np,MPI_FLOAT,nbN,62,g,np,MPI_FLOAT,nbS,62,cart,&st_);
    }
    if(hb.size()!=size_t(4)*ncol) hb.assign(size_t(4)*ncol,0.0f);
    float *s0_=hb.data(),*s1_=s0_+ncol,*r0_=s1_+ncol,*r1_=r0_+ncol;
    if(nbE!=MPI_PROC_NULL||nbW!=MPI_PROC_NULL)
    {
        for(int m=0;m<ncol;++m) {s0_[m]=g[size_t(m)*nw+1]; s1_[m]=g[size_t(m)*nw+ny];}
        MPI_Sendrecv(s0_,ncol,MPI_FLOAT,nbE,63,r1_,ncol,MPI_FLOAT,nbW,63,cart,&st_);
        MPI_Sendrecv(s1_,ncol,MPI_FLOAT,nbW,64,r0_,ncol,MPI_FLOAT,nbE,64,cart,&st_);
    }
    //  (the buffers of a wall are zero)
    for(int m=0;m<ncol;++m) {g[size_t(m)*nw]=r0_[m]; g[size_t(m)*nw+ny+1]=r1_[m];}
}

void fnpf_laplace_planes::start(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *f, slice &Fifsf, int kind, double cf, bool keep)
{
    typedef reefmg_planes M;
    const double t0=MPI_Wtime();

    //  the stage
    if(count!=p->count || kind==1) {slot=-1; count=p->count;}
    slot=MIN(slot+1,nst-1);
    stage &S=st[slot];
    tnow=p->simtime+p->dt*(slot==1?0.5:1.0);
    //  a step done once more (an iteration with a structure, fdm_fnpf::lidp): the solutions of the step before it are taken
    //  out of the lists; that of this stage is the start value, if it is of the same time
    if(slot==0)
    {
        fb_ok=false;
        for(int a=0;a<nst;++a)
        {
            st[a].held=false;
            while(st[a].n>0 && st[a].tt[0]>p->simtime+1.0e-9*p->dt)
            {
                stage &A=st[a];
                const int old=A.s[0];
                const double told=A.tt[0];
                for(int b=0;b<SVM-1;++b) {A.s[b]=A.s[b+1]; A.tt[b]=A.tt[b+1];}
                A.s[SVM-1]=old;
                --A.n;
                A.held=fabs(told-p->simtime-p->dt*(a==1?0.5:1.0))<1.0e-9*p->dt;
                dpoly=false;
            }
        }
    }
    bool again=S.held;                 // the start value stands at its place
    S.held=false;
    sn=0; used=-1; wd=0.0f;
    if(!again)
    start_form(p,slot,kind,cf);

    //  the place of the new solution: that of the oldest one
    const int place=S.s[SVM-1];
    std::vector<float> &G=S.h[place];
    if(G.empty()) G.assign(size_t(nx+2)*nz*nw,0.0f);

    if(lean)
    bed_node(p,c,pgc,f);

    double fm=0.0;
    const bool reltol=p->A430>0.0;
    if(reltol)
    {
        double a[2]={0.0,0.0};
        for(i=0;i<nx;++i)
        for(j=0;j<ny;++j)
        if(p->wet[IJ]==1) {a[0]+=Fifsf(i,j); a[1]+=1.0;}
        MPI_Allreduce(MPI_IN_PLACE,a,2,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
        fm=a[1]>0.0?a[0]/a[1]:0.0;
    }

    //  three planes of Fi (k = -1 .. nz) and of the start value; again: the start value stands in G
    auto TP=[&](int ii){return T.data()+size_t((ii+3)%3)*(nz+2)*nr;};
    auto XP=[&](int ii){return X.data()+size_t((ii+3)%3)*nz*nr;};
    auto plane=[&](int ii)
    {
        double *t=TP(ii);
        const int is=(ii==-1&&wallS)?0:(ii==nx&&wallN)?nx-1:ii;
        load(f,is,t);
        if(lean)
        {
            const double *g=gb->V+s0+is*rJ,*e=Fifsf.V+s0+is*rJ;
            std::memcpy(t+H-1,g-1,size_t(nw)*sizeof(double));
            std::memcpy(t+size_t(nz+1)*nr+H-1,e-1,size_t(nw)*sizeof(double));
        }
        for(int kk=0;kk<nz+2;++kk)
        {
            double *y=t+long(kk)*nr;
            if(wallE) y[H-1]=y[H];
            if(wallW) y[H+ny]=y[H+ny-1];
        }

        float *g=&G[size_t(ii+1)*nz*nw];
        const size_t o=size_t(ii+1)*nz*nw;
        const long n=long(nz)*nw;
        bool dryp=false;
        if(!lean)
        {
            const int *wt=p->wet+s0+is*rJ;
            for(int jj=-1;jj<=ny;++jj) if(wt[jj]!=1) dryp=true;
        }
        if(again) {}
        else
        if(sn==0)
        for(int kk=0;kk<nz;++kk)
        {
            const double *RST x=t+long(kk+1)*nr+H-1;
            float *RST y=g+long(kk)*nw;
            for(int e=0;e<nw;++e) y[e]=float(x[e]);
        }
        else
        if(sn==2)
        {
            const float a=float(sc[0]),b=float(sc[1]);
            const float *RST x=sh[0]+o,*RST y=sh[1]+o;
            for(long e=0;e<n;++e) g[e]=a*x[e]+b*y[e];
        }
        else
        if(sn==3)
        {
            const float a=float(sc[0]),b=float(sc[1]),d=float(sc[2]);
            const float *RST x=sh[0]+o,*RST y=sh[1]+o,*RST z=sh[2]+o;
            for(long e=0;e<n;++e) g[e]=a*x[e]+b*y[e]+d*z[e];
        }
        else
        {
            const float a=float(sc[0]),b=float(sc[1]),d=float(sc[2]),q=float(sc[3]);
            const float *RST x=sh[0]+o,*RST y=sh[1]+o,*RST z=sh[2]+o,*RST v=sh[3]+o;      // v: the place of g itself
            if(wd==0.0f)
            for(long e=0;e<n;++e) g[e]=a*x[e]+b*y[e]+d*z[e]+q*v[e];
            else
            {
                const float *RST dd=D.data()+o;
                const float c=wd;
                for(long e=0;e<n;++e) g[e]=a*x[e]+b*y[e]+d*z[e]+q*v[e]+c*dd[e];
            }
        }
        if(dryp && sn>0 && !again)
        {
            //  a dry column keeps its Fi; one that was dry when a solution was kept starts from Fi as well
            const int *wt=p->wet+s0+is*rJ;
            for(int jj=-1;jj<=ny;++jj)
            if(wt[jj]!=1) for(int kk=0;kk<nz;++kk) g[long(kk)*nw+jj+1]=float(t[long(kk+1)*nr+jj+H]);
        }
        double *RST x=XP(ii);
        for(int kk=0;kk<nz;++kk)
        {
            const float *RST y=g+long(kk)*nw;
            double *RST z=x+long(kk)*nr+H-1;
            for(int e=0;e<nw;++e) z[e]=double(y[e]);
        }
    };

    double sb=0.0,sbm=0.0,rr=0.0;
    const double *const zn=p->ZN+p->marge,*const dzn=p->DZN+p->marge,*const dzp=p->DZP+p->marge;
    const int J0=H,J1=H+ny;

    double *RST yw=&w[0],*RST ye=&w[nr],*RST ryc=&w[2*nr];
    for(j=0;j<ny;++j)
    {
        yw[j+H]=1.0/(p->DYP[JP]*p->DYN[JP]);
        ye[j+H]=1.0/(p->DYP[JM1]*p->DYN[JP]);
        ryc[j+H]=1.0/(p->DYP[JP]+p->DYP[JM1]);
    }

    //  the columns, the right-hand side and the residual of the start value
    auto assemble=[&]()
    {
    plane(-1);
    plane(0);
    for(i=0;i<nx;++i)
    {
        plane(i+1);

        const long s=s0+i*rJ-H;
        const double dxn=1.0/(p->DXP[IP]*p->DXN[IP]),dxs=1.0/(p->DXP[IM1]*p->DXN[IP]);
        const double rxc=1.0/(p->DXP[IP]+p->DXP[IM1]);
        double *RST on=&w[3*nr],*RST mN=&w[4*nr],*RST mS=&w[5*nr],*RST mW=&w[6*nr],*RST mE=&w[7*nr];
        bool dry=false;
        if(lean)
        {
            if(i==0) for(int e=3*nr;e<8*nr;++e) w[e]=1.0;
        }
        else
        {
            const int *RST wt=p->wet+s;
            for(int J=J0;J<J1;++J)
            {
                on[J]=wt[J]==1?1.0:0.0;
                mN[J]=wt[J+rJ]==1?1.0:0.0; mS[J]=wt[J-rJ]==1?1.0:0.0; mW[J]=wt[J+1]==1?1.0:0.0; mE[J]=wt[J-1]==1?1.0:0.0;
            }
            for(int J=J0;J<J1;++J) if(on[J]*mN[J]*mS[J]*mW[J]*mE[J]!=1.0) dry=true;
        }
        const double cN=(i==nx-1&&wallN)?0.0:1.0,cS=(i==0&&wallS)?0.0:1.0;

        const double *RST WL=c->WL.V+s,*RST bxv=c->Bx.V+s,*RST byv=c->By.V+s,*RST exv=c->Ex.V+s,*RST eyv=c->Ey.V+s;
        const double *RST bxxv=c->Bxx.V+s,*RST byyv=c->Byy.V+s,*RST exxv=c->Exx.V+s,*RST eyyv=c->Eyy.V+s,*RST szv=p->sigz+s;
#define CF(m) double *RST c_##m=mg.column(M::m,i)
        CF(cn);CF(cs);CF(cw);CF(ce);CF(n0);CF(s0);CF(w0);CF(e0);CF(p0);CF(t0);CF(h);CF(g);CF(d);CF(q);CF(a);CF(b);
#undef CF
        double *RST bxW=&w[8*nr],*RST byW=&w[9*nr],*RST vx=&w[10*nr],*RST vy=&w[11*nr];
        const double A0=1.0/(dzp[-1]*dzn[0]),B0=1.0/(dzp[-1]*dzn[-1]),C0=1.0/(dzn[0]+dzn[-1]),z0=zn[0],dz0=dzn[0];

        //  the columns: the sigma metrics of fnpf_sigma_col as polynomials in sigma, a dry neighbour is a wall
        for(int J=J0;J<J1;++J)
        {
            const double W=fabs(WL[J])>1.0e-20?WL[J]:1.0e-5,iW=1.0/W;
            const double bx=bxv[J],by=byv[J],ex=exv[J],ey=eyv[J],sz=szv[J];
            const double bw=bx*iW,ew=ex*iW,dw=by*iW,fw=ey*iW;
            const double tb=bxxv[J]-bx*bw+byyv[J]-by*dw,te=exxv[J]-ex*ew+eyyv[J]-ey*fw;
            const double ux=bw+ew,uy=dw+fw,sx=bx+ex,sy=by+ey,be=(bx*ex+by*ey)*iW*iW;
            const double O=on[J];
            bxW[J]=bw; byW[J]=dw; vx[J]=ux; vy[J]=uy;
            const double g_=O*(bw*bw+dw*dw+sz*sz),d_=O*(-2.0*(bw*ux+dw*uy)),q_=O*(ux*ux+uy*uy);
            const double a_=O*(tb*iW-(bw*sx+dw*sy)*iW-be),b_=O*(-(tb+te)*iW+(ux*sx+uy*sy)*iW+2.0*be);
            c_g[J]=g_; c_d[J]=d_; c_q[J]=q_; c_a[J]=a_; c_b[J]=b_;
            c_cn[J]=-dxn*O*mN[J]*cN; c_cs[J]=-dxs*O*mS[J]*cS;
            c_cw[J]=-yw[J]*O*mW[J];  c_ce[J]=-ye[J]*O*mE[J];
            //  the bed row, its ghost node by the bed boundary condition
            const double s2=g_+z0*(d_+z0*q_),sxx=a_+z0*b_;
            const double mt=-(s2*A0+sxx*C0),mb=-(s2*B0-sxx*C0);
            const double den=sz+bx*(bw-z0*ux)+by*(dw-z0*uy);
            const double kx=mb*2.0*dz0*bx/den*rxc,ky=mb*2.0*dz0*by/den*ryc[J];
            c_n0[J]=(-dxn*O+kx)*mN[J]*cN; c_s0[J]=(-dxs*O-kx)*mS[J]*cS;
            c_w0[J]=(-yw[J]*O+ky)*mW[J];  c_e0[J]=(-ye[J]*O-ky)*mE[J];
            c_t0[J]=mt+mb;
        }
        if(wallE) c_ce[J0]=c_e0[J0]=0.0;
        if(wallW) c_cw[J1-1]=c_w0[J1-1]=0.0;
        for(int J=J0;J<J1;++J)
        {
            c_h[J]=-(c_cn[J]+c_cs[J]+c_cw[J]+c_ce[J]);
            c_p0[J]=-(c_n0[J]+c_s0[J]+c_w0[J]+c_e0[J]+c_t0[J]);
        }
        mg.plane_ready(i);

        //  the right-hand side (explicit cross terms, the surface node) and the residual of the start value
        const double *Tc=TP(i),*Tn=TP(i+1),*Ts=TP(i-1),*Xc=XP(i),*Xn=XP(i+1),*Xs=XP(i-1);
        for(int kk=0;kk<nz;++kk)
        {
            const double z=zn[kk],Ck=1.0/(dzn[kk]+dzn[kk-1]),Ak=1.0/(dzp[kk-1]*dzn[kk]),Bk=1.0/(dzp[kk-1]*dzn[kk-1]);
            const double *RST fp=Tc+long(kk+2)*nr,*RST fd=Tc+long(kk)*nr;                 // k+1, k-1
            const double *RST np=Tn+long(kk+2)*nr,*RST nd=Tn+long(kk)*nr,*RST sp=Ts+long(kk+2)*nr,*RST sd=Ts+long(kk)*nr;
            const double *RST x=Xc+long(kk)*nr,*RST xn=Xn+long(kk)*nr,*RST xs=Xs+long(kk)*nr;
            const double *RST xp=kk<nz-1?x+nr:x,*RST xm=kk>0?x-nr:x;
            double *RST ro=R.data()+long(kk)*nr;
            const double cx=2.0*rxc*Ck,cy=2.0*Ck;

            if(!dry)
            for(int J=J0;J<J1;++J)
            ro[J]=cx*(bxW[J]-z*vx[J])*(np[J]-sp[J]-nd[J]+sd[J])+cy*ryc[J]*(byW[J]-z*vy[J])*(fp[J+1]-fp[J-1]-fd[J+1]+fd[J-1]);
            else
            for(int J=J0;J<J1;++J)
            {
                const double a1=mN[J]!=0.0?np[J]:fp[J],a2=mS[J]!=0.0?sp[J]:fp[J],a3=mN[J]!=0.0?nd[J]:fd[J],a4=mS[J]!=0.0?sd[J]:fd[J];
                const double b1=mW[J]!=0.0?fp[J+1]:fp[J],b2=mE[J]!=0.0?fp[J-1]:fp[J],b3=mW[J]!=0.0?fd[J+1]:fd[J],b4=mE[J]!=0.0?fd[J-1]:fd[J];
                ro[J]=on[J]*(cx*(bxW[J]-z*vx[J])*(a1-a2-a3+a4)+cy*ryc[J]*(byW[J]-z*vy[J])*(b1-b2-b3+b4));
            }
            if(kk==nz-1)
            {
                double *RST v=&w[12*nr];
                for(int J=J0;J<J1;++J)
                {
                    const double mt=-((c_g[J]+z*(c_d[J]+z*c_q[J]))*Ak+(c_a[J]+z*c_b[J])*Ck);
                    ro[J]-=mt*fp[J];
                    v[J]=ro[J]+mt*fm;
                }
                if(reltol) sbm+=square(v+J0,ny);
            }
            const double e=square(ro+J0,ny);
            sb+=e;
            if(kk<nz-1) sbm+=e;

            if(kk==0)
            for(int J=J0;J<J1;++J)
            ro[J]-=c_p0[J]*x[J]+c_n0[J]*xn[J]+c_s0[J]*xs[J]+c_w0[J]*x[J+1]+c_e0[J]*x[J-1]+c_t0[J]*xp[J];
            else
            if(kk<nz-1)
            for(int J=J0;J<J1;++J)
            {
                const double s2=c_g[J]+z*(c_d[J]+z*c_q[J]),sxx=c_a[J]+z*c_b[J];
                ro[J]-=c_h[J]*x[J]+(c_cn[J]*xn[J]+c_cs[J]*xs[J])+(c_cw[J]*x[J+1]+c_ce[J]*x[J-1])
                      +s2*(Ak*(x[J]-xp[J])+Bk*(x[J]-xm[J]))-sxx*Ck*(xp[J]-xm[J]);
            }
            else
            for(int J=J0;J<J1;++J)
            {
                const double s2=c_g[J]+z*(c_d[J]+z*c_q[J]),sxx=c_a[J]+z*c_b[J];
                ro[J]-=c_h[J]*x[J]+(c_cn[J]*xn[J]+c_cs[J]*xs[J])+(c_cw[J]*x[J+1]+c_ce[J]*x[J-1])
                      +s2*(Ak*x[J]+Bk*(x[J]-xm[J]))+sxx*Ck*xm[J];
            }
            rr+=square(ro+J0,ny);
        }
        mg.set_residual(i,R.data());
    }
    };
    const bool all=!(keep&&coarse);
    mg.begin(all);
    assemble();
    double red[3]={sb,sbm,rr};
    MPI_Allreduce(MPI_IN_PLACE,red,3,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    const double bn=sqrt(red[0]),bm=sqrt(red[1]),r0=sqrt(red[2]);
    double rn=r0;
    //  A 430: relative to the right-hand side of the potential without its mean (fnpf_laplace_cds2)
    const double target=reltol?MAX(p->A430*bm,1.0e-12*bn):p->N44*bn;

    const double t1=MPI_Wtime();
    mg.prepare(all);
    coarse=true;
    const double t2=MPI_Wtime();

    //  Fi = start value + correction; the surface derivative and the bed node for the next stage
    int nwt=npt;
    while(nwt>2&&(szw->weights(nwt)==nullptr)) nwt=nwt==7?5:(nwt==5?3:2);
    const double *wz=szw->weights(nwt);
    std::vector<char> done(nx+2,0);
    const bool dkeep=(sn==SVM);
    if(dkeep && D.empty()) D.assign(size_t(nx+2)*nz*nw,0.0f);
    auto add=[&](int ii,const float *x)
    {
        const bool in=(ii>=0&&ii<nx);
        float *g=&G[size_t(ii+1)*nz*nw];
        double *n=N.data();
        const long col=q0+ii*sI;
        if(!done[ii+1])
        for(int kk=0;kk<nz;++kk)
        {
            const float *RST a=g+long(kk)*nw,*RST b=x+long(kk)*nr+H-1;
            double *RST y=n+long(kk)*nr+H-1;
            for(int e=0;e<nw;++e) y[e]=double(a[e])+double(b[e]);
        }
        else
        for(int kk=0;kk<nz;++kk)
        for(int e=0;e<nw;++e) n[long(kk)*nr+H-1+e]=f[col+(e-1)*sJ+kk]+double(x[long(kk)*nr+H-1+e]);
        //  what the solves add to the polynomial in time
        const float old=done[ii+1]?1.0f:wd;
        done[ii+1]=1;

        for(int kk=0;kk<nz;++kk)
        {
            const double *RST y=n+long(kk)*nr+H-1;
            float *RST a=g+long(kk)*nw;
            for(int e=0;e<nw;++e) a[e]=float(y[e]);
            if(!dkeep) continue;
            const float *RST b=x+long(kk)*nr+H-1;
            float *RST dd=&D[size_t(ii+1)*nz*nw+long(kk)*nw];
            if(old==0.0f) for(int e=0;e<nw;++e) dd[e]=b[e];
            else          for(int e=0;e<nw;++e) dd[e]=old*dd[e]+b[e];
            if(wallE) dd[0]=0.0f;
            if(wallW) dd[nw-1]=0.0f;
        }
        std::memcpy(&fb[size_t(ii+1)*nr+H-1],n+H-1,size_t(nw)*sizeof(double));

        //  the last stage of the step: the nodes below the bed of the plane before, for the readers of Fi after the step
        if(lean && slot==nst-1 && ii>0)
        {
            bed_row(p,c,ii-1);
            const double *RST gg=gb->V+s0+(ii-1)*rJ,*RST f0=&fb[size_t(ii)*nr+H];
            double *RST y=f+col-sI;
            for(int e=0;e<ny;++e)
            {
                const double v=gg[e]-f0[e];
                double *u=y+e*sJ;
                u[-1]=f0[e]+v; u[-2]=f0[e]+2.0*v; u[-3]=f0[e]+3.0*v;
            }
        }

        const int *wt=p->wet+s0+ii*rJ;
        const double *es=Fifsf.V+s0+ii*rJ;
        const int a0=in?(wallE?0:-1):0,a1=in?(wallW?ny:ny+1):ny;
        if((ii==-1&&wallS)||(ii==nx&&wallN)) return;
        for(int j0=a0;j0<a1;j0+=8)
        {
            const int m=MIN(8,a1-j0);
            if(lean)
            {
                double *RST y=f+col+j0*sJ;
                for(int kk=0;kk<nz;++kk)
                {
                    const double *RST u=n+long(kk)*nr+H+j0;
                    if(m==8) for(int e=0;e<8;++e) y[e*sJ+kk]=u[e];
                    else     for(int e=0;e<m;++e) y[e*sJ+kk]=u[e];
                }
                for(int e=0;e<m;++e) {double *u=y+e*sJ+nz; u[0]=u[1]=u[2]=u[3]=es[j0+e];}
            }
            else
            for(int e=0;e<m;++e)
            if(wt[j0+e]==1)
            {
                double *y=f+col+(j0+e)*sJ;
                for(int kk=0;kk<nz;++kk) y[kk]=n[long(kk)*nr+H+j0+e];
            }
        }
        if(!in) return;
        if(!lean) return;
        double *RST fs=rows->Fis->V+s0+ii*rJ;
        std::memcpy(rows->Fit->V+s0+ii*rJ,n+long(nz-1)*nr+H,size_t(ny)*sizeof(double));
        for(int e=0;e<ny;++e) fs[e]=wz[0]*es[e];
        for(int m=1;m<nwt;++m)
        {
            const double *RST y=n+long(nz-m)*nr+H;
            const double v=wz[m];
            for(int e=0;e<ny;++e) fs[e]+=v*y[e];
        }
    };

    int it=mg.solve(target,p->N46,rn,add);
    if(it<0)
    {
        //  the solve needs the numbers of the columns in double: once more from the same start value
        again=true;
        mg.begin(true);
        assemble();
        mg.prepare(true);
        rn=r0;
        it=mg.solve(target,p->N46,rn,add);
    }
    if(!done[1])
    {
        //  the start value met the tolerance
        std::vector<float> zero(size_t(nz)*nr,0.0f);
        for(i=-1;i<=nx;++i) add(i,zero.data());
    }
    halo(G);
    const double t3=MPI_Wtime();
    i=j=k=0;

    //  the start value: what it left, and the new solution in the list
    if(used>=0 && S.n==SVM && bn>0.0 && r0>0.0)
    {
        const double lr=log10(r0/bn),a=S.m[used]==0?1.0:0.25;
        S.lr[used]+=a*(lr-S.lr[used]);
        ++S.m[used];
        for(int a=0;a<3;++a) if(S.m[a]>0&&(S.m[S.form]==0||S.lr[a]<S.lr[S.form])) S.form=a;
    }
    dpoly=dkeep;
    if(dkeep && wallS) std::fill(D.begin(),D.begin()+size_t(nz)*nw,0.0f);
    if(dkeep && wallN) std::fill(D.end()-size_t(nz)*nw,D.end(),0.0f);
    for(int a=SVM-1;a>0;--a) {S.s[a]=S.s[a-1]; S.tt[a]=S.tt[a-1];}
    S.s[0]=place;
    S.tt[0]=tnow;
    S.n=MIN(S.n+1,SVM);

    if(!(rn==rn)) p->solver_error=1;
    p->solveriter=it;
    p->final_res=bn>0.0?rn/bn:0.0;
    p->poissoniter=it;
    p->poissontime=t3-t1;
    p->laplacetime+=p->poissontime;

    fnpf_prof::sub(fnpf_prof::mg_total,t3-t1);
    fnpf_prof::sub(fnpf_prof::mg_coarsen,t2-t1);
    fnpf_prof::sub(fnpf_prof::mg_solve,t3-t2);
    fnpf_prof::sub(fnpf_prof::kr_precond,mg.t_cyc-tc-(mg.t_halo-th)-(mg.t_red-tr));
    fnpf_prof::sub(fnpf_prof::kr_halo,mg.t_halo-th);
    fnpf_prof::sub(fnpf_prof::kr_reduce,mg.t_red-tr);
    tc=mg.t_cyc; th=mg.t_halo; tr=mg.t_red;

    if(p->mpirank==0 && p->count%p->P12==0 && !solver_print_quiet())
    {
        cout<<"REEFMG planes cycles "<<it<<"  res "<<setprecision(3)<<(bn>0.0?r0/bn:0.0)<<" (start "<<used<<") -> "<<p->final_res
            <<"  assembly "<<t1-t0<<" s  coarsen "<<t2-t1<<" s  solve "<<t3-t2<<" s"<<endl;
        cout<<"Fi_iter: "<<p->poissoniter<<"  Fi_time: "<<setprecision(3)<<p->poissontime<<endl;
    }
    if(rn>1.5*target && p->mpirank==0 && p->count%p->P12==0)
    cout<<"REEFMG WARNING - the solve stopped at res "<<p->final_res<<", above N 44 = "<<p->N44<<endl;
}
