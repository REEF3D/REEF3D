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

#include"fnpf_fsf_rows.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"slice4.h"
#include<mpi.h>
#include<cmath>
#include<cstring>

#define RST __restrict__

namespace
{
enum {NC=18};

//  the coefficients of one WENO5 reconstruction: 0-8 smoothness indicators, 9-11 ideal weights, 12-17 the stencils,
//      S1 = q4 + c12 (q3-q4) + c13 (q5-q4),  S2 = q3 + c14 (q4-q3) + c15 (q2-q3),  S3 = q2 + c16 (q1-q2) + c17 (q3-q2)
//  for both sides of the upwinding, constant in a row (x) or an entry per cell (y)
struct coef_x
{
    double v[2][NC];
    inline double operator()(int s, int m, int) const {return v[s][m];}
};
struct coef_y
{
    const double *v[2][NC];
    inline double operator()(int s, int m, int j) const {return v[s][m][j];}
};
}

fnpf_fsf_rows::fnpf_fsf_rows(lexer *p) : weno_nug_func(p)
{
    // the coefficient set of the uniform flux, as ddweno_f_nug
    uf=vf=wf=0;

    Fis = new slice4(p);
    Fit = new slice4(p);
    const int ny=p->knoy;
    cy.assign(size_t(2)*NC*ny,0.0);
    dF.assign(size_t(ny)+8,0.0);
    dE=dF;
    vel=dF;
    if(p->j_dir==1)
    for(int jj=0;jj<ny;++jj)
    for(int s=0;s<2;++s)
    {
        double v[NC];
        side(s,qfy[jj+marge][vf],cfy[jj+marge][vf],isfy[jj+marge][vf],v);
        for(int m=0;m<NC;++m) cy[(size_t(s)*NC+m)*ny+jj]=v[m];
    }
}

fnpf_fsf_rows::~fnpf_fsf_rows()
{
    delete Fis;
    delete Fit;
}

//  the coefficients of a side (0: positive, 1: negative velocity) from the tables of weno_nug_func at one index
void fnpf_fsf_rows::side(int s, double *const *q, const double *c, double *const *is, double *v)
{
    const int r=3*s;
    for(int m=0;m<3;++m)
    {
        for(int e=0;e<3;++e) v[3*m+e]=is[r+m][e];
        v[9+m]=c[r+m];
    }
    if(s==0)
    {
        v[12]=q[0][0]; v[13]=-q[0][1];
        v[14]=q[1][0]; v[15]=-q[1][1];
        v[16]=q[2][0]; v[17]= q[2][1];
    }
    else
    {
        v[12]= q[3][0]; v[13]=q[3][1];
        v[14]=-q[4][1]; v[15]=q[4][0];
        v[16]=-q[5][1]; v[17]=q[5][0];
    }
}

bool fnpf_fsf_rows::weno(lexer *p) const
{
    return (p->A311==4 || p->A311==5) && p->A318==0 && p->A312!=3 && p->j_dir==1;
}

//  WENO5 gradients of two fields from their face differences: F[m], E[m] the face i-3+m of every cell. The upwind side
//  by the sign of vel, 0 for vel = 0. The arithmetic of weno5_nug with one division (w_i = c_i/a_i over their sum)
template<class CF>
void fnpf_fsf_rows::row(const CF &C, const double *RST vl, const double *const *F, const double *const *E,
                        double *RST fx, double *RST ex, int n)
{
    const double psi=1.0e-6;
    for(int f=0;f<2;++f)
    {
        const double *const *D=f==0?F:E;
        const double *RST d0=D[0],*RST d1=D[1],*RST d2=D[2],*RST d3=D[3],*RST d4=D[4],*RST d5=D[5];
        double *RST out=f==0?fx:ex;
        for(int j=0;j<n;++j)
        {
            const bool up=vl[j]>0.0;
#define SEL(m) const double c##m=up?C(0,m,j):C(1,m,j)
            SEL(0);SEL(1);SEL(2);SEL(3);SEL(4);SEL(5);SEL(6);SEL(7);SEL(8);SEL(9);SEL(10);SEL(11);SEL(12);SEL(13);SEL(14);SEL(15);SEL(16);SEL(17);
#undef SEL
            const double q1=up?d0[j]:d1[j],q2=up?d1[j]:d2[j],q3=up?d2[j]:d3[j],q4=up?d3[j]:d4[j],q5=up?d4[j]:d5[j];
            const double d12=q1-q2,d23=q2-q3,d34=q3-q4,d54=q5-q4;
            const double is1=c0*d54*d54+c1*d54*d34+c2*d34*d34;
            const double is2=c3*d23*d23-c4*d34*d23+c5*d34*d34;
            const double is3=c6*d12*d12-c7*d23*d12+c8*d23*d23;
            const double p1=is1+psi,p2=is2+psi,p3=is3+psi;
            const double a1=p1*p1,a2=p2*p2,a3=p3*p3;
            const double t1=c9*a2*a3,t2=c10*a1*a3,t3=c11*a1*a2;
            const double s1=q4+c12*d34+c13*d54;
            const double s2=q3-c14*d34+c15*d23;
            const double s3=q2+c16*d12-c17*d23;
            const double v=(t1*s1+t2*s2+t3*s3)/(t1+t2+t3);
            out[j]=vl[j]!=0.0?v:0.0;
        }
    }
}

void fnpf_fsf_rows::fsfdisc(lexer *p, fdm_fnpf *c, slice &eta, slice &Fifsf)
{
    const int nx=p->knox,ny=p->knoy;
    const long J=p->jmax;
    i=j=0;
    const long s0=IJ;
    const double *DXP=p->DXP+marge,*DXN=p->DXN+marge;
    const double *RST DYP=p->DYP+marge,*RST DYN=p->DYN+marge;

    //  face differences in x of six planes
    std::vector<double> &B=dx;
    if(B.size()!=size_t(12)*ny) B.assign(size_t(12)*ny,0.0);
    auto FX=[&](int ii){return B.data()+size_t((ii+6)%6)*ny;};
    auto EX=[&](int ii){return B.data()+size_t((ii+6)%6+6)*ny;};
    auto face=[&](int ii)
    {
        const double r=1.0/DXP[ii];
        const double *RST f=Fifsf.V+s0+ii*J,*RST e=eta.V+s0+ii*J;
        double *RST a=FX(ii),*RST b=EX(ii);
        for(int jj=0;jj<ny;++jj) {a[jj]=(f[jj+J]-f[jj])*r; b[jj]=(e[jj+J]-e[jj])*r;}
    };
    for(int ii=-3;ii<2;++ii) face(ii);

    coef_y Y;
    for(int s=0;s<2;++s) for(int m=0;m<NC;++m) Y.v[s][m]=&cy[(size_t(s)*NC+m)*ny];

    for(int ii=0;ii<nx;++ii)
    {
        face(ii+2);
        const double *RST f=Fifsf.V+s0+ii*J,*RST e=eta.V+s0+ii*J;
        double *RST v=vel.data();
        const long q=s0+ii*J;

        coef_x X;
        for(int s=0;s<2;++s) side(s,qfx[ii+marge][uf],cfx[ii+marge][uf],isfx[ii+marge][uf],X.v[s]);
        const double rx=1.0/(DXP[ii]+DXP[ii-1]);
        for(int jj=0;jj<ny;++jj) v[jj]=(f[jj+J]-f[jj-J])*rx;
        {
        const double *F[6],*E[6];
        for(int m=0;m<6;++m) {F[m]=FX(ii-3+m); E[m]=EX(ii-3+m);}
        row(X,v,F,E,c->Fx.V+q,c->Ex.V+q,ny);
        }
        {
        double *RST x=c->Exx.V+q;
        const double *RST a=EX(ii),*RST b=EX(ii-1);
        const double r=1.0/DXN[ii];
        for(int jj=0;jj<ny;++jj) x[jj]=(a[jj]-b[jj])*r;
        }
        std::memcpy(c->Exu.V+q,c->Ex.V+q,size_t(ny)*sizeof(double));

        {
        double *RST a=dF.data(),*RST b=dE.data();                      // a[m]: the face m-3
        for(int jj=-3;jj<ny+2;++jj) {const double r=1.0/DYP[jj]; a[jj+3]=(f[jj+1]-f[jj])*r; b[jj+3]=(e[jj+1]-e[jj])*r;}
        for(int jj=0;jj<ny;++jj) v[jj]=(f[jj+1]-f[jj-1])/(DYP[jj]+DYP[jj-1]);
        const double *F[6],*E[6];
        for(int m=0;m<6;++m) {F[m]=a+m; E[m]=b+m;}
        row(Y,v,F,E,c->Fy.V+q,c->Ey.V+q,ny);
        double *RST x=c->Eyy.V+q;
        for(int jj=0;jj<ny;++jj) x[jj]=(b[jj+3]-b[jj+2])/DYN[jj];
        }
        std::memcpy(c->Eyu.V+q,c->Ey.V+q,size_t(ny)*sizeof(double));
    }
}

//  the water depth of the stage
void fnpf_fsf_rows::depth(lexer *p, fdm_fnpf *c, slice &eta)
{
    const int ny=p->knoy;
    i=j=0;
    const long s0=IJ,J=p->jmax;
    const double wd=p->wd;
    for(int ii=0;ii<p->knox;++ii)
    {
        const long q=s0+ii*J;
        const double *RST e=eta.V+q,*RST b=c->bed.V+q;
        double *RST w=c->WL.V+q;
        for(int jj=0;jj<ny;++jj) {const double v=e[jj]+wd-b[jj]; w[jj]=v>0.0?v:0.0;}
    }
}

void fnpf_fsf_rows::kinematic(lexer *p, fdm_fnpf *c, double *Kv)
{
    const int ny=p->knoy;
    i=j=0;
    const long s0=IJ,J=p->jmax;
    for(int ii=0;ii<p->knox;++ii)
    {
        const long q=s0+ii*J;
        const double *RST fx=c->Fx.V+q,*RST fy=c->Fy.V+q,*RST ex=c->Exu.V+q,*RST ey=c->Eyu.V+q,*RST fz=c->Fz.V+q;
        double *RST k_=Kv+q;
        for(int jj=0;jj<ny;++jj)
        k_[jj]=-fx[jj]*ex[jj]-fy[jj]*ey[jj]+fz[jj]*(1.0+ex[jj]*ex[jj]+ey[jj]*ey[jj]);
    }
}

void fnpf_fsf_rows::dynamic(lexer *p, fdm_fnpf *c, const double *eta, double *Kv)
{
    const int ny=p->knoy;
    i=j=0;
    const long s0=IJ,J=p->jmax;
    const double g=fabs(p->W22);
    for(int ii=0;ii<p->knox;++ii)
    {
        const long q=s0+ii*J;
        const double *RST fx=c->Fx.V+q,*RST fy=c->Fy.V+q,*RST ex=c->Ex.V+q,*RST ey=c->Ey.V+q,*RST fz=c->Fz.V+q,*RST e=eta+q;
        double *RST k_=Kv+q;
        for(int jj=0;jj<ny;++jj)
        k_[jj]=-0.5*fx[jj]*fx[jj]-0.5*fy[jj]*fy[jj]+0.5*fz[jj]*fz[jj]*(1.0+ex[jj]*ex[jj]+ey[jj]*ey[jj])-g*e[jj];
    }
}

void fnpf_fsf_rows::sum(lexer *p, slice &r, double a, slice &x, double b, slice *y, double g, slice &z)
{
    const int ny=p->knoy;
    i=j=0;
    const long s0=IJ,J=p->jmax;
    for(int ii=0;ii<p->knox;++ii)
    {
        const long q=s0+ii*J;
        double *o=r.V+q;
        const double *u=x.V+q,*w=z.V+q;
        if(y!=nullptr)
        {
            const double *t=y->V+q;
            for(int jj=0;jj<ny;++jj) o[jj]=a*u[jj]+b*t[jj]+g*w[jj];
        }
        else
        for(int jj=0;jj<ny;++jj) o[jj]=a*u[jj]+g*w[jj];
    }
}

void fnpf_fsf_rows::copy(lexer *p, slice &r, slice &x)
{
    i=j=0;
    const long s0=IJ,J=p->jmax;
    for(int ii=0;ii<p->knox;++ii)
    std::memcpy(r.V+s0+ii*J,x.V+s0+ii*J,size_t(p->knoy)*sizeof(double));
}

void fnpf_fsf_rows::wvel(lexer *p, fdm_fnpf *c)
{
    const int ny=p->knoy;
    i=j=0;
    const long s0=IJ,J=p->jmax;
    for(int ii=0;ii<p->knox;++ii)
    {
        const long q=s0+ii*J;
        double *RST o=c->Fz.V+q;
        const double *RST a=p->sigz+q,*RST b=Fis->V+q;
        for(int jj=0;jj<ny;++jj) o[jj]=a[jj]*b[jj];
    }
}

void fnpf_fsf_rows::velocities(lexer *p, fdm_fnpf *c, slice &Fifsf)
{
    const int ny=p->knoy;
    i=j=0;
    const long s0=IJ,J=p->jmax;
    const double s=p->ZN[p->knoz+marge],rz=1.0/p->DZN[p->knoz+marge];
    const double *RST DYP=p->DYP+marge;
    const double lim=p->N61,in=0.95*p->N61;
    for(int ii=0;ii<p->knox;++ii)
    {
        const long q=s0+ii*J;
        const double *RST f=Fifsf.V+q,*RST t=Fit->V+q,*RST WL=c->WL.V+q;
        const double *RST bx=c->Bx.V+q,*RST by=c->By.V+q,*RST ex=c->Ex.V+q,*RST ey=c->Ey.V+q,*RST fz=c->Fz.V+q;
        double *RST u=c->Us.V+q,*RST v=c->Vs.V+q,*RST w=c->Ws.V+q;
        const double rx=1.0/(p->DXP[ii+marge]+p->DXP[ii-1+marge]);
        for(int jj=0;jj<ny;++jj)
        {
            const double W=fabs(WL[jj])>1.0e-20?WL[jj]:1.0e-5,iW=1.0/W;
            const double dz=(f[jj]-t[jj])*rz;
            u[jj]=(f[jj+J]-f[jj-J])*rx+((1.0-s)*bx[jj]-s*ex[jj])*iW*dz;
            v[jj]=(f[jj+1]-f[jj-1])/(DYP[jj]+DYP[jj-1])+((1.0-s)*by[jj]-s*ey[jj])*iW*dz;
            w[jj]=fz[jj];
        }
        //  the columns next to the wave generation (velcalc_sig)
        if(ii+p->origin_i<=5)
        for(double *x : {u,v,w})
        for(int jj=0;jj<ny;++jj)
        {
            if(x[jj]<=-lim) x[jj]=-in;
            if(x[jj]>=lim)  x[jj]=in;
        }
    }
}

void fnpf_fsf_rows::diffusion(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f, int gcval, double fac, double dtal)
{
    const int ny=p->knoy;
    i=j=0;
    const int s0=IJ,J=p->jmax;

    al.clear();
    for(int ii=0;ii<p->knox;++ii)
    {
        const double *RST v=c->vb.V+s0+ii*J;
        double m=0.0;
        for(int jj=0;jj<ny;++jj) m=m>fabs(v[jj])?m:fabs(v[jj]);
        if(m>0.0)
        for(int jj=0;jj<ny;++jj)
        if(v[jj]!=0.0) al.push_back(s0+ii*J+jj);
    }
    const int n=int(al.size());
    if(pgc->globalisum(n)==0)
    return;

    //  the rows of fnpf_fsfbc::damping; behind a wall the value of the ghost cell as the stage finds it
    ac.resize(size_t(5)*n);
    ab.resize(n);
    const size_t N=size_t(p->imax)*p->jmax;
    if(bp.size()!=N) {bp.assign(N,0.0); bs.assign(N,0.0);}
    bq.assign(size_t(5)*n,0.0);
    double *x=f.V,*ph=bp.data(),*sh=bs.data();
    double *RST r=&bq[0],*RST r0=&bq[n],*RST pj=&bq[size_t(2)*n],*RST vj=&bq[size_t(3)*n],*RST tj=&bq[size_t(4)*n];

    for(int m=0;m<n;++m)
    {
        const int q=al[m],ii=(q-s0)/J,jj=(q-s0)%J;
        const double v=fac*c->vb.V[q];
        double *a=&ac[size_t(5)*m];
        a[0]=-v/(p->DXP[ii+marge]*p->DXN[ii+marge]);
        a[1]=-v/(p->DXP[ii-1+marge]*p->DXN[ii+marge]);
        a[2]=-v/(p->DYP[jj+marge]*p->DYN[jj+marge]);
        a[3]=-v/(p->DYP[jj-1+marge]*p->DYN[jj+marge]);
        a[4]=-(a[0]+a[1]+a[2]+a[3])+1.0/dtal;
        double b=x[q]/dtal;
        const int nb[4]={q+J,q-J,q+1,q-1};
        for(int e=0;e<4;++e)
        if(p->flagslice4[nb[e]]<0) {b-=a[e]*x[nb[e]]; a[e]=0.0;}
        ab[m]=b;
    }
    pgc->gcsl_start4(p,f,gcval);

    auto mult=[&](const double *u, double *y)
    {
        for(int m=0;m<n;++m)
        {
            const int q=al[m];
            const double *a=&ac[size_t(5)*m];
            y[m]=a[4]*u[q]+a[0]*u[q+J]+a[1]*u[q-J]+a[2]*u[q+1]+a[3]*u[q-1];
        }
    };
    auto reduce=[&](double *v, int k) {MPI_Allreduce(MPI_IN_PLACE,v,k,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);};

    std::fill(bp.begin(),bp.end(),0.0);
    std::fill(bs.begin(),bs.end(),0.0);
    mult(x,r);
    double rj=0.0;
    for(int m=0;m<n;++m) {r[m]=ab[m]-r[m]; r0[m]=pj[m]=r[m]; rj+=r[m]*r[m];}
    reduce(&rj,1);

    //  the stop of sflow_bicgstab: |r| over the number of columns
    const double lim=p->N44*double(p->cellnumtot2D);
    double rn=sqrt(rj);
    int it=0;
    while(rn>=lim && it<p->N46)
    {
        for(int m=0;m<n;++m) ph[al[m]]=pj[m]/ac[size_t(5)*m+4];
        pgc->gcslparaxijk_single(p,ph,4);
        mult(ph,vj);
        double s=0.0;
        for(int m=0;m<n;++m) s+=vj[m]*r0[m];
        reduce(&s,1);
        if(!(fabs(s)>1.0e-300)) break;
        const double alpha=rj/s;
        double sn=0.0;
        for(int m=0;m<n;++m) {r[m]-=alpha*vj[m]; sn+=r[m]*r[m];}
        reduce(&sn,1);
        if(sqrt(sn)<lim)
        {
            for(int m=0;m<n;++m) x[al[m]]+=alpha*ph[al[m]];
            ++it;
            break;
        }
        for(int m=0;m<n;++m) sh[al[m]]=r[m]/ac[size_t(5)*m+4];
        pgc->gcslparaxijk_single(p,sh,4);
        mult(sh,tj);
        double w[2]={0.0,0.0};
        for(int m=0;m<n;++m) {w[0]+=tj[m]*r[m]; w[1]+=tj[m]*tj[m];}
        reduce(w,2);
        const double om=w[1]>0.0?w[0]/w[1]:0.0;
        double e[2]={0.0,0.0};
        for(int m=0;m<n;++m)
        {
            x[al[m]]+=alpha*ph[al[m]]+om*sh[al[m]];
            r[m]-=om*tj[m];
            e[0]+=r[m]*r0[m];
            e[1]+=r[m]*r[m];
        }
        reduce(e,2);
        ++it;
        rn=sqrt(e[1]);
        if(!(fabs(om*rj)>1.0e-300)) break;
        const double beta=alpha*e[0]/(om*rj);
        for(int m=0;m<n;++m) pj[m]=r[m]+beta*(pj[m]-om*vj[m]);
        rj=e[0];
    }
    p->solveriter=it;
}

//  c->breaking and c->vb of the steepness and the depth criterion (bx, by: work arrays)
void fnpf_fsf_rows::breaking(lexer *p, fdm_fnpf *c, ghostcell *pgc, sliceint &bx, sliceint &by, slice &eta, slice &eta_n, double alpha, bool reset)
{
    const long o=long(0-p->imin)*p->jmax+(0-p->jmin),s=p->jmax;
    const int nx=p->knox,ny=p->knoy;
    const size_t all=size_t(p->imax)*p->jmax*sizeof(int);

    if(reset)
    for(int ii=0;ii<nx;++ii) std::memset(c->breaking.V+o+ii*s,0,size_t(ny)*sizeof(int));

    pgc->gcsl_start4int(p,c->breaking,50);

    //  steepness
    if((p->A351==2 || p->A351==3) && p->count>1)
    {
        const double a=p->A355;
        std::memset(bx.V,0,all);
        std::memset(by.V,0,all);
        for(int ii=0;ii<nx;++ii)
        {
            const long q=o+ii*s;
            const double *RST ex=c->Ex.V+q,*RST ey=c->Ey.V+q;
            int *RST x=bx.V+q,*RST y=by.V+q;
            for(int jj=0;jj<ny;++jj) x[jj]=ex[jj]>a?20:(ex[jj]<-a?10:0);
            for(int jj=0;jj<ny;++jj) y[jj]=ey[jj]>a?20:(ey[jj]<-a?10:0);
        }
        pgc->gcsl_start4int(p,bx,50);
        pgc->gcsl_start4int(p,by,50);

        //  a slope 10 reaches one cell up and two down the axis, a slope 20 two up and one down
        for(int ii=0;ii<nx;++ii)
        {
            const long q=o+ii*s;
            const int *RST x=bx.V+q,*RST y=by.V+q;
            int *RST b=c->breaking.V+q;
            for(int jj=0;jj<ny;++jj)
            {
                const int h=(x[jj]|x[jj-s]|x[jj+s]|y[jj]|y[jj-1]|y[jj+1])!=0;
                const int e=(x[jj-2*s]==20)|(x[jj+2*s]==10)|(y[jj-2]==20)|(y[jj+2]==10);
                b[jj]=(h|e)!=0?1:b[jj];
            }
        }
    }

    //  depth
    if((p->A351==1 || p->A351==3) && p->count>1)
    {
        const double dt=alpha*p->dt,a=p->A354;
        std::memset(bx.V,0,all);
        for(int ii=0;ii<nx;++ii)
        {
            const long q=o+ii*s;
            const double *RST e=eta.V+q,*RST en=eta_n.V+q,*RST WL=c->WL.V+q;
            const int *RST wt=p->wet+q;
            int *RST x=bx.V+q;
            for(int jj=0;jj<ny;++jj)
            x[jj]=(((e[jj]-en[jj])/dt > a*sqrt(9.81*WL[jj])) & (wt[jj]==1))?2:0;
        }
        pgc->gcsl_start4int(p,bx,50);

        for(int ii=0;ii<nx;++ii)
        {
            const long q=o+ii*s;
            const int *RST x=bx.V+q;
            int *RST b=c->breaking.V+q;
            for(int jj=0;jj<ny;++jj)
            b[jj]=(x[jj]|x[jj-s]|x[jj-2*s]|x[jj+s]|x[jj+2*s]|x[jj-1]|x[jj-2]|x[jj+1]|x[jj+2])!=0?2:b[jj];
        }
    }

    //  the viscosity: whole next to a breaking cell, half around
    const double v1=p->A365,v2=0.5*p->A365;
    for(int ii=0;ii<nx;++ii)
    {
        const long q=o+ii*s;
        const int *RST b=c->breaking.V+q;
        double *RST v=c->vb.V+q;
        for(int jj=0;jj<ny;++jj)
        {
            const int f=b[jj]|b[jj-s]|b[jj+s]|b[jj-1]|b[jj+1];
            const int r=b[jj-s-1]|b[jj-s+1]|b[jj+s-1]|b[jj+s+1]|b[jj-2*s]|b[jj+2*s]|b[jj-2]|b[jj+2];
            v[jj]=((b[jj]==0)&(r!=0))?v2:(f!=0?v1:0.0);
        }
    }
}

//  fnpf_breaking::zone_viscosity: x = 1 in the cells of the depth criterion
void fnpf_fsf_rows::depth_cells(lexer *p, fdm_fnpf *c, sliceint &x)
{
    const long o=long(0-p->imin)*p->jmax+(0-p->jmin);
    for(int ii=0;ii<p->knox;++ii)
    {
        const int *RST b=c->breaking.V+o+ii*long(p->jmax);
        int *RST y=x.V+o+ii*long(p->jmax);
        for(int jj=0;jj<p->knoy;++jj) y[jj]=b[jj]>=2?1:0;
    }
}

//  y = 1 where a cell of x within two rows and two columns is 1
void fnpf_fsf_rows::zone(lexer *p, sliceint &x, sliceint &y)
{
    const long o=long(0-p->imin)*p->jmax+(0-p->jmin),s=p->jmax;
    const int ny=p->knoy;
    std::vector<int> w(ny+4);
    for(int ii=0;ii<p->knox;++ii)
    {
        const int *RST a=x.V+o+ii*s-2;
        int *RST b=w.data(),*RST h=y.V+o+ii*s;
        int any=0;
        for(int jj=0;jj<ny+4;++jj) {b[jj]=a[jj]|a[jj-s]|a[jj+s]|a[jj-2*s]|a[jj+2*s]; any|=b[jj];}
        if(any==0) std::memset(h,0,size_t(ny)*sizeof(int));
        else
        for(int jj=0;jj<ny;++jj) h[jj]=b[jj]|b[jj+1]|b[jj+2]|b[jj+3]|b[jj+4];
    }
}

//  c->breaklog and the number of breaking cells
int fnpf_fsf_rows::log_cells(lexer *p, fdm_fnpf *c)
{
    const long o=long(0-p->imin)*p->jmax+(0-p->jmin);
    int n=0;
    for(int ii=0;ii<p->knox;++ii)
    {
        const int *RST b=c->breaking.V+o+ii*long(p->jmax);
        int *RST y=c->breaklog.V+o+ii*long(p->jmax);
        for(int jj=0;jj<p->knoy;++jj) {y[jj]=b[jj]>0?1:0; n+=y[jj];}
    }
    return n;
}
