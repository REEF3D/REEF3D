// REEFMG planes (reefmg_planes.h): the FNPF Laplace solver of the CPU ranks without stored rows, with a real MPI.
// Architect: Hans Bihs
//
// Build and run (any MPI; --oversubscribe where there are fewer cores than ranks):
//   mpicxx -O3 -march=native -std=c++20 -I../../src reefmg_planes_test.cpp ../../src/reefmg_planes.cpp -o reefmg_planes_test
//   for n in 1 2 3 4 6 9 12; do mpirun --oversubscribe -np $n ./reefmg_planes_test || break; done
//
// The matrix is that of the sigma-coordinate Laplace equation under a sea of 24 waves over a flat or a sloping bed (the
// coefficients of fnpf_laplace_cds2), stretched to the surface; the right-hand side a wave and noise in all rows. Checks,
// for even and odd grid sizes and for every division of the ranks np = npx x npy (blocks of odd size included):
//   - the residual formed here, cell by cell from the numbers of the columns, is below the tolerance (1e-10 of the
//     right-hand side) and that reported by the solver to the round-off of the right-hand side in single precision
//   - the solution is the same on every division to 1e-7 of its maximum (5e-7 in the basin of 100 m x 150 m and 600 m depth):
//     the operator has its numbers in single precision
//   - at most 16 V-cycles for ten digits (24, 20, 12: the problems below), with blocks of at least 8 x 8 columns. The last
//     grid has blocks that stay odd on many levels (225, 113, 57, ..); its limit holds for blocks of 24 x 24 and more
//   - solves after the first ones (coarse levels kept) give the same solution
#include"reefmg_planes.h"
#include<cmath>
#include<cstdio>
#include<cstdlib>
#include<vector>

typedef reefmg_planes P;
static int nfail=0,me=0,np=1;
static void check(bool ok, const char *t, double a, double b)
{
    if(!ok) ++nfail;
    if(me==0 && !ok) printf("  FAIL  %s: %.3e (limit %.3e)\n",t,a,b);
}

struct problem {int gx,gy,nz; double dx,depth,slope,beta; int cyc; double tol;};

static std::vector<double> solve(const problem &q, int npx, int npy, int reps, int &cyc)
{
    int dm[2]={npx,npy},per[2]={0,0},cr[2];
    MPI_Comm cart;
    MPI_Cart_create(MPI_COMM_WORLD,2,dm,per,0,&cart);
    MPI_Cart_coords(cart,me,2,cr);
    auto lo=[](int n,int p,int r){return int(long(n)*r/p);};
    const int ox=lo(q.gx,npx,cr[0]),oy=lo(q.gy,npy,cr[1]),nx=lo(q.gx,npx,cr[0]+1)-ox,ny=lo(q.gy,npy,cr[1]+1)-oy,nz=q.nz,H=P::H;
    const double dx=q.dx;

    std::vector<double> N(nz+1),S(nz),A(nz),B(nz),C(nz);
    for(int k=0;k<=nz;++k) N[k]=1.0-sinh(q.beta*(1.0-double(k)/nz))/sinh(q.beta);
    for(int k=0;k<nz;++k)
    {
        const double du=N[k+1]-N[k],dl=k>0?N[k]-N[k-1]:du,dc=0.5*(du+dl);
        S[k]=N[k]; A[k]=1.0/(dc*du); B[k]=1.0/(dc*dl); C[k]=1.0/(du+dl);
    }

    P M;
    std::vector<double> hx(nx+2,dx),hy(ny+2,dx);
    std::vector<double> G(size_t(q.gx)*q.gy*nz,0.0);
    if(!M.setup(cart,nx,ny,nz,hx.data(),hy.data())) {check(false,"setup",1,0); return G;}
    M.layers(S.data(),A.data(),B.data(),C.data());
    const int nr=M.nr();

    auto eta=[&](double x,double y)
    {
        double e=0.0;
        for(int w=0;w<24;++w) {const double L=dx*(8+6*w),th=-1.0+0.09*w*((w*7)%5-2),k=2.0*M_PI/L; e+=0.0125/k*cos(k*(x*cos(th)+y*sin(th))+w*w);}
        return e;
    };
    auto bed=[&](double x){return q.depth*(1.0-0.7*q.slope*x/(q.gx*dx));};
    auto rhs=[&](int i,int j,int k)
    {
        unsigned long s=(unsigned long)((i+ox)*100003L+(j+oy))*2654435761UL+k*40503UL;
        s^=s>>13; s*=0x5bd1e995; s^=s>>15;
        const double kk=2.0*M_PI/(40.0*dx);
        return cos(kk*(i+ox)*dx+0.3*kk*(j+oy)*dx)*exp(kk*(S[k]-1.0)*q.depth)+((s&0xffff)/65536.0-0.5)*(k==nz-1?10.0:1.0);
    };

    //  a column: the NC numbers
    std::vector<double> col(size_t(P::NC)*nx*ny);
    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const double x=(i+ox)*dx,y=(j+oy)*dx,h=dx,c=1.0/dx/dx;
        const double e0=eta(x,y),ex=(eta(x+h,y)-eta(x-h,y))/2/h,ey=(eta(x,y+h)-eta(x,y-h))/2/h;
        const double exx=(eta(x+h,y)-2*e0+eta(x-h,y))/h/h,eyy=(eta(x,y+h)-2*e0+eta(x,y-h))/h/h;
        const double W=e0+bed(x),bx=(bed(x+h)-bed(x-h))/2/h,sz=1.0/W,bw=bx/W,ew=ex/W,fw=ey/W,ux=bw+ew;
        double *o=&col[(size_t(i)*ny+j)*P::NC];
        const double wn=i+ox==q.gx-1?0:-c,ws=i+ox==0?0:-c,ww=j+oy==q.gy-1?0:-c,we=j+oy==0?0:-c;
        o[P::cn]=wn; o[P::cs]=ws; o[P::cw]=ww; o[P::ce]=we; o[P::h]=-(wn+ws+ww+we);
        const double g=bw*bw+sz*sz,d=-2.0*bw*ux,e=ux*ux+fw*fw,be=bx*ex/W/W;
        const double a=-bx*bw/W-bw*(bx+ex)/W-be,b=-(-bx*bw+exx-ex*ew+eyy-ey*fw)/W+(ux*(bx+ex)+fw*ey)/W+2.0*be;
        o[P::g]=g; o[P::d]=d; o[P::q]=e; o[P::a]=a; o[P::b]=b;
        const double mb=-(g*B[0]-a*C[0]),t=-(g*A[0]+a*C[0])+mb,sl=mb*2.0*(N[1]-N[0])*bx/((sz+bx*bw)*2.0*dx);
        o[P::n0]=wn!=0&&ws!=0?wn+sl:wn; o[P::s0]=wn!=0&&ws!=0?ws-sl:ws; o[P::w0]=ww; o[P::e0]=we;
        o[P::t0]=t; o[P::p0]=-(o[P::n0]+o[P::s0]+ww+we+t);
    }

    std::vector<double> X(size_t(nx)*nz*ny),R(size_t(nz)*nr,0.0);
    double rn0=0.0,rn=0.0;
    for(int r=0;r<reps;++r)
    {
        std::fill(X.begin(),X.end(),0.0);
        int it=-1;
        for(int again=0;again<1;++again)
        {
            M.begin(r==0||again==1);
            rn=0.0;
            for(int i=0;i<nx;++i)
            {
                for(int m=0;m<P::NC;++m) for(int j=0;j<ny;++j) M.column(m,i)[j+H]=col[(size_t(i)*ny+j)*P::NC+m];
                M.plane_ready(i);
                for(int k=0;k<nz;++k) for(int j=0;j<ny;++j) {const double v=rhs(i,j,k); R[size_t(k)*nr+j+H]=v; rn+=v*v;}
                M.set_residual(i,R.data());
            }
            MPI_Allreduce(MPI_IN_PLACE,&rn,1,MPI_DOUBLE,MPI_SUM,cart);
            rn=rn0=sqrt(rn);
            M.prepare(r==0||again==1);
            it=M.solve(1.0e-10*rn0,100,rn,[&](int i,const float *x,const float *y)
            {
                if(i<0||i>=nx) return;
                for(int k=0;k<nz;++k) for(int j=0;j<ny;++j) {const size_t n=size_t(k)*nr+j+H; X[(size_t(i)*nz+k)*ny+j]=double(x[n])+(y!=nullptr?double(y[n]):0.0);}
            });
        }
        cyc=it;
    }
    check(rn<=1.0e-10*rn0,"residual of the solver",rn/rn0,1.0e-10);

    for(int i=0;i<nx;++i) for(int k=0;k<nz;++k) for(int j=0;j<ny;++j)
    G[(size_t(i+ox)*nz+k)*q.gy+j+oy]=X[(size_t(i)*nz+k)*ny+j];
    MPI_Allreduce(MPI_IN_PLACE,G.data(),int(G.size()),MPI_DOUBLE,MPI_SUM,cart);

    //  the residual from the solution of all ranks
    auto at=[&](int i,int j,int k){return (i+ox<0||j+oy<0||i+ox>=q.gx||j+oy>=q.gy)?0.0:G[(size_t(i+ox)*nz+k)*q.gy+j+oy];};
    double rr=0.0;
    for(int i=0;i<nx;++i) for(int j=0;j<ny;++j)
    {
        const double *o=&col[(size_t(i)*ny+j)*P::NC];
        for(int k=0;k<nz;++k)
        {
            double v=rhs(i,j,k);
            if(k==0)
            v-=o[P::p0]*at(i,j,0)+o[P::n0]*at(i+1,j,0)+o[P::s0]*at(i-1,j,0)+o[P::w0]*at(i,j+1,0)+o[P::e0]*at(i,j-1,0)+o[P::t0]*at(i,j,1);
            else
            {
                const double s=S[k],s2=o[P::g]+s*(o[P::d]+s*o[P::q]),sx=o[P::a]+s*o[P::b];
                v-=(o[P::h]+s2*(A[k]+B[k]))*at(i,j,k)+o[P::cn]*at(i+1,j,k)+o[P::cs]*at(i-1,j,k)+o[P::cw]*at(i,j+1,k)+o[P::ce]*at(i,j-1,k)
                  -(k<nz-1?(s2*A[k]+sx*C[k])*at(i,j,k+1):0.0)-(s2*B[k]-sx*C[k])*at(i,j,k-1);
            }
            rr+=v*v;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&rr,1,MPI_DOUBLE,MPI_SUM,cart);
    check(sqrt(rr)<1.0e-7*rn0,"residual formed here",sqrt(rr)/rn0,1.0e-7);
    M.close();
    MPI_Comm_free(&cart);
    return G;
}

int main(int ac, char **av)
{
    MPI_Init(&ac,&av);
    MPI_Comm_size(MPI_COMM_WORLD,&np);
    MPI_Comm_rank(MPI_COMM_WORLD,&me);

    const problem Q[]={{75,43,10,1.0,10.0,1.0,2.5,16,1.0e-7},{76,44,10,1.0,10.0,1.0,2.5,16,1.0e-7},
                       {61,90,12,1.667,600.0,0.0,2.875,24,5.0e-7},
                       {64,64,8,25.0,600.0,0.0,2.875,20,1.0e-7},{59,37,5,6.25,10.0,0.7,2.5,12,1.0e-7},
                       {225,113,8,4.0,600.0,0.0,2.875,14,1.0e-7}};
    for(const problem &q:Q)
    {
        //  the solution of the first division is the reference of the others; that of one rank by the files below
        std::vector<double> ref;
        char name[200];
        snprintf(name,200,"reefmg_planes_%d_%d_%d.bin",q.gx,q.gy,q.nz);
        if(FILE *f=np>1?fopen(name,"rb"):nullptr)
        {
            ref.resize(size_t(q.gx)*q.gy*q.nz);
            if(fread(ref.data(),8,ref.size(),f)!=ref.size()) ref.clear();
            fclose(f);
        }
        for(int npx=1;npx<=np;++npx)
        {
            if(np%npx!=0 || (npx>1&&q.gx/npx<4) || (npx<np&&q.gy*npx/np<4)) continue;
            int cyc=0;
            std::vector<double> X=solve(q,npx,np/npx,1,cyc);
            if(ref.empty()) ref=X;
            double d=0.0,m=0.0;
            for(size_t n=0;n<X.size();++n) {d=std::max(d,fabs(X[n]-ref[n])); m=std::max(m,fabs(ref[n]));}
            check(d<q.tol*m,"against the other divisions",d/m,q.tol);
            //  (strips of five columns have no coarse grid across them)
            const int least=q.gx>200?24:8;
            if(q.gx/npx>=least && q.gy*npx/np>=least) check(cyc<=q.cyc,"V-cycles",cyc,q.cyc);
            int c2=0;
            X=solve(q,npx,np/npx,12,c2);
            double d2=0.0;
            for(size_t n=0;n<X.size();++n) d2=std::max(d2,fabs(X[n]-ref[n]));
            check(d2<q.tol*m,"twelfth solve",d2/m,q.tol);
            if(me==0) printf("%3dx%3dx%2d  depth %5.0f m  ranks %dx%d: %2d V-cycles, differences %.1e %.1e\n",q.gx,q.gy,q.nz,q.depth,npx,np/npx,cyc,d/m,d2/m);
        }
        if(np==1) if(FILE *f=fopen(name,"wb")) {fwrite(ref.data(),8,ref.size(),f); fclose(f);}
    }
    if(me==0) printf("%s\n",nfail==0?"ALL PASS":"FAILED");
    MPI_Finalize();
    return nfail==0?0:1;
}
