// Architect: Hans Bihs
// Unit test of the waves around structures and islands for the diffraction of REEF3D::SEASTATE (A 718 4): src/seastate_mildslope
//
//   g++ -std=c++20 -O2 -I src -I ThirdParty/eigen-5.0.0 Regression/unit/seastate_mildslope_test.cpp src/seastate_mildslope.cpp src/seastate_dispersion.cpp -o /tmp/seastate_mildslope_test
//   /tmp/seastate_mildslope_test
#include"seastate_mildslope.h"
#include"seastate_dispersion.h"
#include<algorithm>
#include<cmath>
#include<complex>
#include<iostream>
#include<string>
#include<vector>

static int nfail = 0;
static void check(bool ok, const std::string &what, double v)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<"  ("<<v<<")"<<std::endl;
    if(!ok) ++nfail;
}

typedef std::complex<double> cplx;
typedef std::vector<std::vector<float>> field;
static const double pi = 3.14159265358979323846;

// the integral of exp(-i pi t^2/2) from minus infinity to u
static cplx fresnel(double u)
{
    const int n = 200+int(60.0*u*u);
    const double a = std::fabs(u), h = a/n;
    cplx s(0.0,0.0);
    for(int q=0; q<n; ++q)
    s += h*std::polar(1.0,-0.5*pi*std::pow((q+0.5)*h,2));
    return cplx(0.5,-0.5)+(u<0.0 ? -s : s);
}

// Sommerfeld 1896: a rigid thin breakwater on x = 0, y < 0, waves towards th
static double sommerfeld(double x, double y, double k, double th)
{
    const double r = std::hypot(x,y);
    auto two = [](double a) {a = std::fmod(a,2.0*pi); return a<0.0 ? a+2.0*pi : a;};
    const double ph = two(std::atan2(x,-y)), p0 = two(std::atan2(-std::cos(th),std::sin(th))), q = 2.0*std::sqrt(k*r/pi);
    const cplx f = cplx(0.5,0.5);
    return std::norm(f*(fresnel(q*std::cos(0.5*(ph-p0)))*std::polar(1.0,k*r*std::cos(ph-p0))
                       +fresnel(q*std::cos(0.5*(ph+p0)))*std::polar(1.0,k*r*std::cos(ph+p0))));
}

int main()
{
    const double h = 10.0, f = 0.125, k = seastate_wavenumber(2.0*pi*f,h), L = 2.0*pi/k;
    field K, X, Y;

    std::cout<<"open water: the incident waves"<<std::endl;
    {
        const int nx = 60, ny = 40;
        seastate_mildslope s(nx,ny,L/12.0,std::vector<double>(nx*ny,h),h);
        s.solve(f,{0.0,0.6,-1.2},K,X,Y);
        double e = 0.0, g = 0.0;
        for(int n=0; n<3; ++n)
        for(int c=0; c<nx*ny; ++c)
        {
        const double t = n==0 ? 0.0 : n==1 ? 0.6 : -1.2;
        e = std::max(e,std::fabs(K[n][c]-1.0));
        g = std::max(g,std::hypot(X[n][c]-std::cos(t),Y[n][c]-std::sin(t)));
        }
        check(e<1.0e-5,"K squared 1 everywhere",e);
        check(g<0.03,"energy flux in the direction of the waves",g);
    }

    std::cout<<"breakwater: the exact solution"<<std::endl;
    for(int thin=0; thin<2; ++thin)
    {
        const int nx = 96, ny = 144, ib = 32, jb = 72;
        const double dx = L/12.0;
        std::vector<double> d(nx*ny,h);
        std::vector<float> bx((nx+1)*ny,-1.0f), by(nx*(ny+1),-1.0f);
        for(int j=0; j<jb; ++j)
        {
            if(thin)
            bx[ib*ny+j] = 1.0f;
            else
            d[ib*ny+j] = 0.0;
        }
        seastate_mildslope s(nx,ny,dx,d,h);
        if(thin)
        s.walls(bx,by);
        const std::vector<double> th = {0.0,-0.4};
        s.solve(f,th,K,X,Y);
        const double xb = thin ? ib*dx : (ib+0.5)*dx;
        for(int n=0; n<2; ++n)
        {
        double e = 0.0;
        int c = 0;
            for(int i=ib+6; i<nx; ++i)
            for(int j=jb-36; j<jb+36; ++j)
            {
            const double q = std::sqrt(sommerfeld((i+0.5)*dx-xb,(j+0.5-jb)*dx,k,th[n]))-std::sqrt(K[n][i*ny+j]);
            e += q*q;
            ++c;
            }
        e = std::sqrt(e/c);
        check(e<0.05,std::string(thin ? "closed faces" : "land cells")+", waves "+(n==0 ? "normal to it" : "23 deg oblique")+", rms of the height behind it",e);
        }
        check(s.residual<1.0e-9,"residual",s.residual);
    }

    std::cout<<"sloping bed: shoaling with a constant energy flux"<<std::endl;
    {
        const int nx = 96, ny = 240;
        const double dx = L/12.0, hs = 0.4*h;
        std::vector<double> d(nx*ny);
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        d[i*ny+j] = h+(hs-h)*0.5*(1.0-std::cos(pi*std::min(1.0,std::max(0.0,(i-12)/60.0))));
        seastate_mildslope s(nx,ny,dx,d,h);
        s.solve(f,{0.0},K,X,Y);
        double q = 0.0;
        int c = 0;
        for(int i=76; i<92; ++i)
        for(int j=ny/2-10; j<ny/2+10; ++j)
        {
        q += K[0][i*ny+j];
        ++c;
        }
        q /= c;
        const double om = 2.0*pi*f;
        const double e = seastate_cg(om,k,h)/seastate_cg(om,seastate_wavenumber(om,hs),hs);
        check(std::fabs(q/e-1.0)<0.03,"K squared over cg0/cg on the shallow part",q/e);
    }

    std::cout<<"round island: symmetry, vertical sides and a beach"<<std::endl;
    {
        const int n = 80;
        const double dx = L/12.0;
        std::vector<double> d(n*n);
        double front[3] = {0.0,0.0,0.0}, asym = 0.0;
        for(int v=0; v<3; ++v)
        {
            for(int i=0; i<n; ++i)
            for(int j=0; j<n; ++j)
            {
            const double r = std::hypot(i+0.5-0.5*n,j+0.5-0.5*n);
            d[i*n+j] = r<12.0 ? 0.0 : v==2 ? std::min(h,h*(r-12.0)/18.0) : h;
            }
        seastate_mildslope b(n,n,dx,d,h);
            if(v>0)
            b.shore(1.0);
        b.solve(f,{0.0},K,X,Y);
            for(int i=2; i<n/2-18; ++i)
            front[v] = std::max(front[v],double(K[0][i*n+n/2]));
            for(int i=0; i<n; ++i)
            for(int j=0; j<n/2; ++j)
            asym = std::max(asym,double(std::fabs(K[0][i*n+j]-K[0][i*n+n-1-j])));
        }
        check(asym<1.0e-4,"symmetric to the axis",asym);
        check(front[0]>1.5,"reflected waves in front of vertical sides",front[0]);
        check(std::fabs(front[1]-front[0])<1.0e-3,"the shore formula keeps them at a vertical side",front[1]-front[0]);
        check(front[2]<0.7*front[0],"a beach reflects less",front[2]);
    }

    std::cout<<(nfail ? "FAILED: "+std::to_string(nfail) : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
