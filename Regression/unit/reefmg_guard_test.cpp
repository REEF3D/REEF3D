// Standalone test of REEFMG for the CFD pressure where the matrix is awkward: closed solids, regions
// without a pressure level, right-hand sides that are not numbers.
// Architect: Hans Bihs
//
// No MPI library needed: mpi_serial/mpi.h stands in for one rank.
//
// Build:
//   c++ -O2 -std=c++20 -Impi_serial -I../../src reefmg_guard_test.cpp ../../src/reefmg_core.cpp
//       ../../src/reefmg_device.cpp ../../src/reefmg_device_metal.cpp -o reefmg_guard_test
// Run:
//   ./reefmg_guard_test         checks (exit code 1 on a failure)
//
// The rows are those of poisson_pcorr: 7-point, 1/(rho dx^2) with water below and air above (1000 and
// 1.2 kg/m3), Neumann at the sides, one pinned cell at the lid, closed faces without a coupling, a cell
// without an open face 1 x = 0. The right-hand side is the divergence of a velocity field that is zero
// on closed faces.
//
// Checks, fp32 (exact operator through sc_operator) and fp64:
//   1. set_part_cells changes nothing, bit for bit, where no cell is solid
//   2. a closed pier in 3D: the iterations do not depend on the unit of length (dx = 1 mm ... 10 m;
//      without set_part_cells 7 ... 26), and no more than two more than those of the tank without it
//   3. a cavity in a solid, no fixed pressure and no net source: 1e-8, no rescue
//   4. the same with a net source - no solution: the rescue takes over, the residual is no larger than
//      that of u = 0, everything finite (plain BiCGStab: |u| 1e13 to 1e27)
//   5. the cavity with a pressure level in one cell (what poisson_regions_pin sets): 1e-8, no rescue
//   6. a NaN in the right-hand side: the solve returns, its residual is not a number

#include "reefmg_core.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <vector>

struct grid
{
    int nx,ny,nz;
    double h;
    std::function<bool(int,int,int)> solid=[](int,int,int){return false;};
    std::function<double(int,int,int)> src=[](int,int,int){return 0.0;};
    int lk=-1,li=0,lj=0;        // a second cell with a fixed level (lk < 0: none)
};

struct rows : sc_operator
{
    std::vector<double> c[7];

    void fine_apply(const sc_level &L,const double *x,double *y) override
    {
        const long sx=(long)(L.ny+2)*L.nz, sy=L.nz;
        for(int i=0;i<L.nx;++i)
        for(int j=0;j<L.ny;++j)
        for(int k=0;k<L.nz;++k)
        {
            const long q=L.idx(i,j,k);
            if(!L.act[q]) continue;
            double v=c[0][q]*x[q]+c[1][q]*x[q+sx]+c[2][q]*x[q-sx]+c[3][q]*x[q+sy]+c[4][q]*x[q-sy];
            if(k<L.nz-1) v+=c[5][q]*x[q+1];
            if(k>0)      v+=c[6][q]*x[q-1];
            y[q]=v;
        }
    }
};

struct result
{
    int it,rescues;
    double rel,umax;
    std::vector<double> u;
};

static double noise(long a)
{
    unsigned long long x=(unsigned long long)a*0x9E3779B97F4A7C15ULL+0x1234567ULL;
    x^=x>>31; x*=0xBF58476D1CE4E5B9ULL; x^=x>>27; x*=0x94D049BB133111EBULL; x^=x>>31;
    return double(x>>11)/9007199254740992.0*2.0-1.0;
}

static result run(const grid &G,int prec,bool part,bool nan=false)
{
    const int nx=G.nx, ny=G.ny, nz=G.nz;
    std::vector<double> hx(nx+2,G.h), hy(ny+2,G.h);
    rows A;
    reefmg_core mg;
    mg.set_precision(prec);
    mg.set_fine_operator(&A);
    mg.set_part_cells(part);
    if(!mg.setup(MPI_COMM_SELF,nx,ny,nz,nx,ny,0,hx.data(),hy.data()))
    {
        printf("setup: %s\n",mg.err());
        exit(1);
    }

    sc_level &L=mg.fine();
    for(auto &v : A.c) v.assign(L.size(),0.0);

    auto in=[&](int i,int j,int k){return i>=0 && j>=0 && k>=0 && i<nx && j<ny && k<nz;};
    auto rho=[&](int k){return k<nz*0.55 ? 1000.0 : 1.2;};
    auto vel=[&](int d,int i,int j,int k)
    {return sin(0.7*M_PI*(i+1.0)/nx+d)+0.3*noise(4L*(((long)(i+1)*(ny+1)+j+1)*(nz+1)+k+1)+d);};
    const int di[6]={1,-1,0,0,0,0}, dj[6]={0,0,1,-1,0,0}, dk[6]={0,0,0,0,1,-1};

    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    for(int k=0;k<nz;++k)
    {
        const long q=L.idx(i,j,k);
        double c[7]={0,0,0,0,0,0,0}, f=0.0;
        bool open=false;

        for(int s=0;s<6;++s)
        {
            const int a=i+di[s], b=j+dj[s], g=k+dk[s];
            if(!in(a,b,g) || G.solid(i,j,k) || G.solid(a,b,g)) continue;
            const double v=1.0/(0.5*(rho(k)+rho(g))*G.h*G.h);
            open=true;
            c[0]+=v;
            c[1+s]=-v;
            f-=(s%2==0 ? vel(s/2,i,j,k) : -vel(s/2,a,b,g))/G.h;
        }

        if(!open)
        c[0]=1.0;
        else
        {
            if((i==0 && j==0 && k==nz-1) || (k==G.lk && i==G.li && j==G.lj)) c[0]+=1.0/(1.2*G.h*G.h);
            f+=G.src(i,j,k)/G.h;
        }

        for(int m=0;m<7;++m) A.c[m][q]=c[m];
        if(prec==32)
        {
            L.pf[q]=c[0]; L.nf[q]=c[1]; L.sf[q]=c[2]; L.wf[q]=c[3]; L.ef[q]=c[4]; L.tf[q]=c[5]; L.bf[q]=c[6];
        }
        else
        {
            L.p[q]=c[0]; L.n[q]=c[1]; L.s[q]=c[2]; L.w[q]=c[3]; L.e[q]=c[4]; L.t[q]=c[5]; L.b[q]=c[6];
        }
        L.f[q]=f;
        L.act[q]=1;
    }
    if(nan) L.f[L.idx(nx/2,ny/2,nz/2)]=std::numeric_limits<double>::quiet_NaN();

    mg.coarsen();
    result R;
    R.rel=1.0;
    R.it=mg.solve_auto(1.0e-8,250,R.rel,1,1,1);
    R.rescues=mg.rescues();
    R.u=L.u;
    R.umax=0.0;
    for(double v : L.u) R.umax = (v==v) ? std::max(R.umax,fabs(v)) : std::numeric_limits<double>::infinity();
    return R;
}

static int failures=0;
static void check(bool ok,const char *what)
{
    printf("%s  %s\n",ok ? "PASS" : "FAIL",what);
    if(!ok) ++failures;
}

int main()
{
    for(int prec : {32,64})
    {
        printf("---- fp%d\n",prec);
        char msg[200];

        grid T;
        T.nx=48; T.ny=48; T.nz=24; T.h=0.01;
        const result t0=run(T,prec,false), t1=run(T,prec,true);
        snprintf(msg,200,"tank without solids: set_part_cells bitwise the same (%d iterations)",t0.it);
        check(t0.it==t1.it && t0.rel==t1.rel && t0.u.size()==t1.u.size()
              && std::memcmp(t0.u.data(),t1.u.data(),t0.u.size()*sizeof(double))==0,msg);

        grid P=T;
        P.solid=[](int i,int j,int){return std::hypot(i-23.5,j-23.5)<8.0;};
        int lo=1000, hi=0;
        double worst=0.0;
        for(double h : {1.0e-3,1.0e-2,1.0e-1,1.0,10.0})
        {
            P.h=h;
            const result r=run(P,prec,true);
            lo=std::min(lo,r.it); hi=std::max(hi,r.it); worst=std::max(worst,r.rel);
        }
        snprintf(msg,200,"closed pier, dx 1 mm to 10 m: %d to %d iterations",lo,hi);
        check(hi-lo<=1 && hi<=t0.it+2 && worst<=1.0e-8,msg);

        grid C;
        C.nx=64; C.ny=1; C.nz=48; C.h=0.01;
        auto cav=[](int i,int,int k){return i>=24 && i<40 && k>=12 && k<28;};
        C.solid=[cav](int i,int j,int k){return i>=18 && i<46 && k>=6 && k<34 && !cav(i,j,k);};
        const result c0=run(C,prec,true);
        snprintf(msg,200,"closed cavity, no net source: %d iterations, res %.1e",c0.it,c0.rel);
        check(c0.rel<=1.0e-8 && c0.rescues==0,msg);

        C.src=[cav](int i,int j,int k){return cav(i,j,k) ? 0.5 : 0.0;};
        const result c1=run(C,prec,true);
        snprintf(msg,200,"closed cavity, net source (no solution): rescued %d, res %.1e after %d iterations, |u| %.1e",
                 c1.rescues,c1.rel,c1.it,c1.umax);
        check(c1.rescues==1 && c1.rel<=1.0 && c1.it<=250 && std::isfinite(c1.umax),msg);

        C.li=30; C.lj=0; C.lk=27;
        const result c2=run(C,prec,true);
        snprintf(msg,200,"the same with a pressure level in the cavity: %d iterations, res %.1e",c2.it,c2.rel);
        check(c2.rel<=1.0e-8 && c2.rescues==0,msg);

        const result n=run(T,prec,true,true);
        check(!(n.rel==n.rel) && n.it<=2,"NaN in the right-hand side: returned as not a number");
    }

    printf("%s\n",failures==0 ? "all passed" : "FAILED");
    return failures==0 ? 0 : 1;
}
