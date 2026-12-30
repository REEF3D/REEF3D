// Standalone test of the pressure solve of the CFD projection on a device (N 60): reefmg_device::set_method(1), one V-cycle
// per iteration with the residual minimised, and reefmg_device::set_sides, coarse levels that keep the distance of a
// fixed value beyond a side and weight the residuals of unequal children with their widths.
// Architect: Hans Bihs
//
// Build (any machine; on macOS the Metal GPU is tested as well):
//   c++ -O2 -std=c++20 -I../../src reefmg_device_min_test.cpp ../../src/reefmg_device.cpp ../../src/reefmg_device_metal.cpp
//       -o reefmg_device_min_test        (macOS: -framework Metal -framework Foundation if the linker asks for them)
// Run: ./reefmg_device_min_test          exit code 1 on a failure
//
// Problem: the pressure of a tank half full of water (density 1000) under air (1.2), a wavy interface smoothed over three
// cells, zero gradient at every side but x+, where the value half a cell beyond the last cell centre is fixed (the outflow
// or beach end of a wave tank). 200 x 40 x 20 cells: halved to 5, 3, 2, 1 cells across.
//
// Checks, reference device (and Metal):
//   1. V-cycles alone: the reduction of the residual per V-cycle after 10 of them below 0.2 with set_sides on levels down to
//      one column, above 0.35 on the levels of REEFMG without (what the tank had before)
//   2. method 1 reaches 1e-6; the residual of its solution, worked out in double from the rows, below 1e-5
//   3. it needs fewer V-cycles than BiCGStab on the levels of REEFMG
//   4. both solutions agree to 1e-4 of the largest value
//   5. with a smooth right-hand side it gets there too

#include "reefmg_device.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <memory>
#include <vector>

static const int NX=200, NY=40, NZ=20;
static int nfail=0;

static void check(const char *what,bool ok,double a,double b)
{
    std::printf("  %-78s %10.3g %10.3g  %s\n",what,a,b,ok? "ok" : "FAILED");
    if(!ok) ++nfail;
}

struct system7
{
    std::vector<double> c[7], f;     // p, x+, x-, y+, y-, z+, z-
    static long id(int i,int j,int k){return (long(i)*NY+j)*NZ+k;}
};

static double inv_rho(double x,double y,double z)
{
    const double h=0.05, eps=1.5*h;
    const double phi=0.5+0.06*std::sin(2.0*M_PI*x/2.3+0.4)*std::cos(1.5*y)-z;
    double H=phi>eps? 1.0 : (phi<-eps? 0.0 : 0.5*(1.0+phi/eps+std::sin(M_PI*phi/eps)/M_PI));
    return 1.0/(H*1000.0+(1.0-H)*1.2);
}

//  the right-hand side: rough, as the divergence of a predictor is, or smooth (the pressure is then large and its
//  round-off times the rows limits what single precision can reach)
static system7 make(bool smooth)
{
    const double h=0.05;
    system7 S;
    for(int m=0;m<7;++m) S.c[m].assign(long(NX)*NY*NZ,0.0);
    S.f.assign(long(NX)*NY*NZ,0.0);
    unsigned seed=12345;
    for(int i=0;i<NX;++i) for(int j=0;j<NY;++j) for(int k=0;k<NZ;++k)
    {
        const long q=system7::id(i,j,k);
        const double x=(i+0.5)*h, y=(j+0.5)*h, z=(k+0.5)*h;
        const double a[6]={inv_rho(x+0.5*h,y,z),inv_rho(x-0.5*h,y,z),inv_rho(x,y+0.5*h,z),
                           inv_rho(x,y-0.5*h,z),inv_rho(x,y,z+0.5*h),inv_rho(x,y,z-0.5*h)};
        const bool wall[6]={false,i==0,j==NY-1,j==0,k==NZ-1,k==0};
        for(int m=0;m<6;++m)
        {
            if(wall[m]) continue;
            S.c[0][q]+=a[m]/(h*h);
            if(m==0 && i==NX-1) continue;       // the fixed value: in the diagonal only
            S.c[m+1][q]=-a[m]/(h*h);
        }
        seed=seed*1103515245u+12345u;
        const double ran=(double)((seed>>16)&32767)/32767.0-0.5;
        S.f[q]=smooth? std::cos(0.7*x)*(1.0+0.3*z)+0.5*ran : ran+0.002*std::cos(0.7*x);
    }
    return S;
}

struct solver
{
    std::unique_ptr<reefmg_device> D;
    int nlev=0;
    rmg_layout L{NX,NY,NZ,true,true};
    long at(int i,int j,int k) const {return k*L.sk+(i+1)*(long)L.si+((i+j)&1)*L.hh+((j+1)>>1);}

    bool make(int device,const system7 &S,bool deep,int sides)
    {
        std::string err;
        D.reset(reefmg_device_create(device,err));
        if(!D) {std::printf("  no device %d: %s\n",device,err.c_str()); return false;}
        std::vector<rmg_level_desc> d;
        std::vector<std::vector<float> > hx,hy;
        rmg_level_desc e={NX,NY,NZ,1,1,1};
        d.push_back(e); hx.emplace_back(NX+2,0.05f); hy.emplace_back(NY+2,0.05f);
        while(true)
        {
            const int ax=d.back().nx, ay=d.back().ny;
            bool cx=ax>=8 || (ax>=2 && ay>=8), cy=ay>=8 || (ay>=2 && ax>=8);
            if(deep && !cx && !cy) {cx=ax>1; cy=ay>1;}
            if(!cx && !cy) break;
            rmg_level_desc c={cx? (ax+1)/2 : ax,cy? (ay+1)/2 : ay,NZ,cx? 2 : 1,cy? 2 : 1,0};
            std::vector<float> X(c.nx+2),Y(c.ny+2);
            for(int i=0;i<c.nx;++i) for(int q=0;q<c.rx;++q) if(c.rx*i+q<ax) X[i+1]+=hx.back()[c.rx*i+q+1];
            for(int j=0;j<c.ny;++j) for(int q=0;q<c.ry;++q) if(c.ry*j+q<ay) Y[j+1]+=hy.back()[c.ry*j+q+1];
            X[0]=X[1]; X[c.nx+1]=X[c.nx]; Y[0]=Y[1]; Y[c.ny+1]=Y[c.ny];
            d.push_back(c); hx.push_back(X); hy.push_back(Y);
        }
        nlev=(int)d.size();
        if(!D->build(d,0,0,true,nullptr,err)) {std::printf("  build: %s\n",err.c_str()); return false;}
        for(int l=0;l<nlev;++l)
        {
            std::memcpy(D->arr(l,RMG_HX),hx[l].data(),4*hx[l].size());
            std::memcpy(D->arr(l,RMG_HY),hy[l].data(),4*hy[l].size());
        }
        const int to[7]={RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B};
        for(int m=0;m<7;++m)
        {
            float *a=(float*)D->arr(0,to[m]);
            for(int i=0;i<NX;++i) for(int j=0;j<NY;++j) for(int k=0;k<NZ;++k) a[at(i,j,k)]=(float)S.c[m][system7::id(i,j,k)];
        }
        unsigned char *act=(unsigned char*)D->arr(0,RMG_ACT);
        for(int i=0;i<NX;++i) for(int j=0;j<NY;++j) for(int k=0;k<NZ;++k) act[at(i,j,k)]=1;
        D->set_sides(sides);
        D->coarsen(nlev);
        return D->sync(err);
    }
    void put(const std::vector<double> &f)
    {
        float *a=(float*)D->arr(0,RMG_F);
        for(int i=0;i<NX;++i) for(int j=0;j<NY;++j) for(int k=0;k<NZ;++k) a[at(i,j,k)]=(float)f[system7::id(i,j,k)];
    }
    std::vector<double> get()
    {
        const float *a=(const float*)D->arr(0,RMG_U);
        std::vector<double> u(long(NX)*NY*NZ);
        for(int i=0;i<NX;++i) for(int j=0;j<NY;++j) for(int k=0;k<NZ;++k) u[system7::id(i,j,k)]=a[at(i,j,k)];
        return u;
    }
};

static double norm(const std::vector<double> &a){double s=0.0; for(double x:a) s+=x*x; return std::sqrt(s);}

static std::vector<double> residual(const system7 &S,const std::vector<double> &f,const std::vector<double> &u)
{
    std::vector<double> r(f);
    const int di[7]={0,1,-1,0,0,0,0}, dj[7]={0,0,0,1,-1,0,0}, dk[7]={0,0,0,0,0,1,-1};
    for(int i=0;i<NX;++i) for(int j=0;j<NY;++j) for(int k=0;k<NZ;++k)
    for(int m=0;m<7;++m)
    {
        const double c=S.c[m][system7::id(i,j,k)];
        if(c!=0.0) r[system7::id(i,j,k)]-=c*u[system7::id(i+di[m],j+dj[m],k+dk[m])];
    }
    return r;
}

//  the mean reduction per V-cycle of the last three of 13 V-cycles
static double alone(solver &A,const system7 &S,int coarse)
{
    std::vector<double> r(S.f);
    double n10=0.0;
    std::string err;
    for(int c=0;c<13;++c)
    {
        if(c==10) n10=norm(r);
        const double s=norm(r);
        for(double &x:r) x/=s;
        A.put(r);
        A.D->vcycle(A.nlev,2,2,0,coarse,1);
        A.D->sync(err);
        r=residual(S,r,A.get());
        for(double &x:r) x*=s;
    }
    return std::pow(norm(r)/n10,1.0/3.0);
}

static void run(int device)
{
    const system7 S=make(false), G=make(true);
    solver O,N;
    if(!O.make(device,S,false,-1) || !N.make(device,S,true,2)) {++nfail; return;}
    std::printf("%s: %d and %d levels\n",N.D->name().c_str(),O.nlev,N.nlev);

    const double fo=alone(O,S,16), fn=alone(N,S,2);
    check("reduction per V-cycle: with the sides (< 0.2), as before (> 0.35)",fn<0.2 && fo>0.35,fn,fo);

    double ro,rn;
    std::string err;
    O.put(S.f); O.D->reset_vcycles(); O.D->set_batch(1);
    const int io=O.D->krylov_gpu(O.nlev,2,2,0,16,1,1e-6,50,ro);
    N.put(S.f); N.D->reset_vcycles(); N.D->set_batch(1); N.D->set_method(1);
    const int in=N.D->krylov_gpu(N.nlev,2,2,0,2,1,1e-6,50,rn);
    O.D->sync(err); N.D->sync(err);
    const std::vector<double> uo=O.get(), un=N.get();
    check("the reduction reached: one V-cycle per iteration, BiCGStab",rn<=1.0001e-6 && ro<=1.0001e-6,rn,ro);
    check("the residual of the solutions in double (< 1e-5)",norm(residual(S,S.f,un))/norm(S.f)<1e-5,
          norm(residual(S,S.f,un))/norm(S.f),norm(residual(S,S.f,uo))/norm(S.f));
    check("V-cycles needed: fewer than BiCGStab, two per iteration",in<2*io-1,in,2*io);
    double d=0.0,m=0.0;
    for(size_t q=0;q<uo.size();++q) {d=std::max(d,std::fabs(uo[q]-un[q])); m=std::max(m,std::fabs(uo[q]));}
    check("the largest difference of the solutions over the largest value (< 1e-4)",d<1e-4*m,d/m,m);

    double rg,rh;
    N.put(G.f); N.D->set_batch(1);
    const int ig=N.D->krylov_gpu(N.nlev,2,2,0,2,1,1e-6,50,rg);
    N.D->set_method(0);
    const int ih=N.D->krylov_gpu(N.nlev,2,2,0,2,1,1e-6,50,rh);
    N.D->sync(err);
    check("a smooth right-hand side: reached, in at most two V-cycles more than BiCGStab",rg<=1.0001e-6 && ig<=2*ih+2,ig,2*ih);
}

int main()
{
    run(2);
#if defined(__APPLE__)
    run(1);
#endif
    std::printf("%s\n",nfail==0? "all checks passed" : "FAILED");
    return nfail==0? 0 : 1;
}
