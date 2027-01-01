// Architect: Hans Bihs
// Unit test of the waves around structures and islands for the diffraction of REEF3D::SEASTATE (A 718 4): src/seastate_mildslope
//
//   g++ -std=c++20 -O2 -I src -I ThirdParty/eigen-5.0.0 Regression/unit/seastate_mildslope_test.cpp src/seastate_mildslope.cpp src/seastate_dispersion.cpp -o /tmp/seastate_mildslope_test -pthread
//   /tmp/seastate_mildslope_test
#include"seastate_mildslope.h"
#include"seastate_dispersion.h"
#include<algorithm>
#include<cmath>
#include<complex>
#include<condition_variable>
#include<cstring>
#include<deque>
#include<iostream>
#include<map>
#include<mutex>
#include<string>
#include<thread>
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

// the ranks that share a frequency, here threads
struct mail
{
    std::mutex m;
    std::condition_variable c;
    std::map<std::pair<int,int>,std::deque<std::vector<char>>> box;
};

struct threads : seastate_team
{
    threads(mail &b, int n, int r) : o(b) {size = n; rank = r;}

    void send(const void *v, size_t bytes, int to) override
    {
        std::lock_guard<std::mutex> l(o.m);
        o.box[{rank,to}].emplace_back(static_cast<const char*>(v),static_cast<const char*>(v)+bytes);
        o.c.notify_all();
    }

    void recv(void *v, size_t bytes, int from) override
    {
        std::unique_lock<std::mutex> l(o.m);
        auto &q = o.box[{from,rank}];
        o.c.wait(l,[&]() {return !q.empty();});
        std::memcpy(v,q.front().data(),bytes);
        q.pop_front();
    }

    void sum(double *v, int n) override
    {
        std::vector<double> u(n);
        if(rank==0)
        {
            for(int r=1; r<size; ++r)
            {
            recv(u.data(),n*sizeof(double),r);
                for(int k=0; k<n; ++k)
                v[k] += u[k];
            }
            for(int r=1; r<size; ++r)
            send(v,n*sizeof(double),r);
        }
        else
        {
        send(v,n*sizeof(double),0);
        recv(v,n*sizeof(double),0);
        }
    }

    mail &o;
};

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
        check(s.residual<2.1e-5,"residual",s.residual);
    }

    std::cout<<"far behind a breakwater, deep in the shadow: the exact solution"<<std::endl;
    {
        const int cw = 8, nx = 45*cw, ny = 30*cw, ib = 2*cw, jb = 20*cw;
        const double dx = L/cw;
        std::vector<double> d(size_t(nx)*ny,h);
        for(int j=0; j<jb; ++j)
        d[size_t(ib)*ny+j] = 0.0;
        seastate_mildslope s(nx,ny,dx,d,h);
        s.solve(f,{0.0},K,X,Y);
        double a = 0.0, b = 0.0;
        for(int i=40*cw; i<41*cw; ++i)
        for(int j=jb-9*cw; j<jb-7*cw; ++j)
        {
        a += std::sqrt(sommerfeld((i-ib)*dx,(j+0.5-jb)*dx,k,0.0))/(2.0*cw*cw);
        b += std::sqrt(double(K[0][size_t(i)*ny+j]))/(2.0*cw*cw);
        }
        check(std::fabs(b-a)<0.02,"38 wave lengths behind it, 8 into the shadow, exact "+std::to_string(a),b);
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

    std::cout<<"a reef that goes on beyond both sides: one-dimensional, without waves from its ends"<<std::endl;
    {
        const int nx = 150, ny = 40;
        const double dx = L/16.0, th[2] = {0.0,0.6};
        std::vector<double> d(size_t(nx)*ny,h);
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        {
        const double x = std::fabs(i-75.0);
        d[size_t(i)*ny+j] = h-0.7*h*std::min(std::max((30.0-x)/20.0,0.0),1.0);
        }
        seastate_mildslope s(nx,ny,dx,d,h,std::vector<double>(),true,true), o(nx,ny,dx,d,h);
        std::vector<std::vector<float>> Ko, Xo, Yo;
        s.solve(f,{th[0],th[1]},K,X,Y);
        o.solve(f,{th[0],th[1]},Ko,Xo,Yo);
        for(int r=0; r<2; ++r)
        {
        double v = 0.0, w = 0.0, fl = 0.0, fm = 0.0;
            for(int i=0; i<nx; ++i)
            {
                for(int j=0; j<ny; ++j)
                {
                v = std::max(v,std::fabs(double(K[r][i*ny+j])-K[r][i*ny+20]));
                w = std::max(w,std::fabs(double(Ko[r][i*ny+j])-Ko[r][i*ny+20]));
                }
            }
            // the energy flux in front of the reef and behind it
            for(int i=5; i<25; ++i)
            {
            fl += X[r][i*ny+20]*K[r][i*ny+20]/20.0;
            fm += X[r][(nx-1-i)*ny+20]*K[r][(nx-1-i)*ny+20]/20.0;
            }
        check(v<1.0e-4,"the same along the reef, "+std::to_string(th[r])+" rad (with ends in open water "+std::to_string(w)+")",v);
        check(std::fabs(fl/fm-1.0)<0.02,"the energy flux in front of it and behind it",fl/fm);
        }
    }

    std::cout<<"high waves run faster: the refraction where Hs grows over a flat bed"<<std::endl;
    {
        const int nx = 96, ny = 240;
        const double om = 2.0*pi*f, th = 0.6, Hm = 0.35*h, A = 0.5*Hm;
        std::vector<float> Hs(nx*ny);
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        Hs[i*ny+j] = float(Hm*0.5*(1.0-std::cos(pi*std::min(1.0,std::max(0.0,(i-6)/50.0)))));
        seastate_mildslope s(nx,ny,L/12.0,std::vector<double>(nx*ny,h),h);
        s.shore(Hs);
        s.solve(f,{th},K,X,Y);

        // Kirby and Dalrymple (1986): the wave number by bisection
        double lo = 0.5*k, hi = k;
        for(int it=0; it<60; ++it)
        {
        const double q = 0.5*(lo+hi), t = std::tanh(q*h), D = (std::cosh(4.0*q*h)+8.0-2.0*t*t)/(8.0*std::pow(std::sinh(q*h),4.0));
        const double w2 = 9.81*q*(1.0+std::pow(t,5.0)*q*q*A*A*D)*std::tanh(q*h+std::pow(q*h/std::sinh(q*h),4.0)*q*A);
        (w2>om*om ? hi : lo) = q;
        }
        const double e = std::asin(k/lo*std::sin(th))-th;
        auto turn = [&]()
        {
        double x = 0.0, y = 0.0;
            for(int i=66; i<82; ++i)
            for(int j=ny/2-10; j<ny/2+10; ++j)
            {
            x += X[0][i*ny+j];
            y += Y[0][i*ny+j];
            }
        return std::atan2(y,x);
        };
        const double q = turn();
        double E = 0.0;
        for(int i=66; i<82; ++i)
        for(int j=ny/2-10; j<ny/2+10; ++j)
        E += K[0][i*ny+j]/320.0;
        const double es = std::cos(th)/std::sqrt(1.0-std::pow(k/lo*std::sin(th),2));
        check(std::fabs(E/es-1.0)<0.03,"the energy flux of linear waves: K squared by the turn alone, "+std::to_string(es),E);
        s.shore(0.0);
        s.solve(f,{th},K,X,Y);
        const double d = q-turn();
        check(k/lo>1.04 && std::fabs(d/e-1.0)<0.1,"turn by Snell with the speed of Kirby and Dalrymple (1986), "+std::to_string(e)+" rad",d);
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
        check(std::fabs(front[1]-front[0])<0.05,"the shore formula keeps them at a vertical side",front[1]-front[0]);
        check(front[2]<0.7*front[0],"a beach reflects less",front[2]);
    }

    std::cout<<"round island on a shoal, long waves: the exact solution (Homma 1950)"<<std::endl;
    {
        // depth hb (r/b)^2 for a < r < b, waves of 107 s: R_n = r^(-1+-s), s^2 = 1 + n^2 - omega^2 b^2/(g hb); outside of the
        // shoal the incident and the outgoing wave. Heights of a few points from that series (scipy)
        const double a = 500.0, b = 1500.0, hb = 9.0, Le = 4500.0;
        const double pt[6][3] = {{-700.0,0.0,2.1223},{-520.0,0.0,5.4434},{0.0,620.0,1.2953},{560.0,0.0,4.8936},{1000.0,300.0,0.8527},{2000.0,0.0,0.4008}};
        double err[2] = {0.0,0.0};
        for(int v=0; v<2; ++v)
        {
        const int n = v==0 ? 80 : 160;
        const double dx = Le/n;
        std::vector<double> d(n*n), sh(n*n);
            for(int i=0; i<n; ++i)
            for(int j=0; j<n; ++j)
            {
            const double r = std::hypot((i+0.5)*dx-0.5*Le,(j+0.5)*dx-0.5*Le);
            d[i*n+j] = r<a ? 0.0 : std::min(hb,hb*r*r/(b*b));
            sh[i*n+j] = r-a;
            }
        seastate_mildslope s(n,n,dx,d,hb,sh);
        s.solve(1.0/107.0,{0.0},K,X,Y);
            for(int q=0; q<6; ++q)
            {
            const double u = (pt[q][0]+0.5*Le)/dx-0.5, w = (pt[q][1]+0.5*Le)/dx-0.5;
            const int i = int(u), j = int(w);
            auto A = [&](int c, int e) {return std::sqrt(double(K[0][c*n+e]));};
            const double g = (1.0-u+i)*((1.0-w+j)*A(i,j)+(w-j)*A(i,j+1))+(u-i)*((1.0-w+j)*A(i+1,j)+(w-j)*A(i+1,j+1));
            err[v] = std::max(err[v],std::fabs(g-pt[q][2]));
            }
        }
        check(err[0]<0.45,"18 cells per wave in the deep part, 6 at the shore: largest error of the height",err[0]);
        check(err[1]<0.15,"half the cell size",err[1]);
    }

    std::cout<<"losses: the energy of a wave falls with exp(-w x/cg)"<<std::endl;
    {
        const int nx = 72, ny = 160;
        const double dx = L/12.0, om = 2.0*pi*f, cg = seastate_cg(om,k,h), w = 0.01;
        std::vector<float> l(nx*ny,0.0f);
        for(int i=24; i<48; ++i)
        for(int j=0; j<ny; ++j)
        l[i*ny+j] = float(w);
        seastate_mildslope s(nx,ny,dx,std::vector<double>(nx*ny,h),h);
        s.loss(l,0.0);
        s.solve(f,{0.0},K,X,Y);
        double q = 0.0;
        for(int i=52; i<64; ++i)
        for(int j=ny/2-6; j<ny/2+6; ++j)
        q += K[0][i*ny+j]/144.0;
        const double e = std::exp(-w*24.0*dx/cg);
        check(std::fabs(q-e)<0.02,"behind two wave lengths of breaking, exact "+std::to_string(e),q);
    }

    std::cout<<"a solid in cells of 20 m, the shoreline between them: all of the waves come back"<<std::endl;
    {
        double lo = 9.0, hi = 0.0, free = 9.0;
        for(int nb=4; nb<=8; ++nb)
        for(int v=0; v<2; ++v)
        {
        const double cell = 20.0, dx = cell/nb, hb = 9.2;
        const int nx = 40*nb, ny = 12*nb;
        std::vector<double> z(nx*ny), d(nx*ny);
            for(int i=0; i<nx; ++i)
            for(int j=0; j<ny; ++j)
            {
            const double u = (i+0.5)*dx/cell-0.5;
            const int a = int(std::floor(u));
            auto D = [&](int q) {return q<30 ? hb : -5.8;};
            z[i*ny+j] = (1.0-u+a)*D(a)+(u-a)*D(a+1);
            d[i*ny+j] = z[i*ny+j]>0.0 ? (v==0 ? hb : z[i*ny+j]) : 0.0;   // up to the wall as deep as in front of it
            }
        seastate_mildslope s(nx,ny,dx,d,hb,z,true,true);
        s.shore(1.0);
            if(v==0)
            s.solid(std::vector<char>(nx*ny,1));
        s.solve(0.13,{0.0},K,X,Y);
        double e = 0.0;
            for(int i=5*nb; i<25*nb; ++i)
            e += K[0][i*ny+ny/2]/(20.0*nb);
            if(v==0)
            {
            lo = std::min(lo,e);
            hi = std::max(hi,e);
            }
            else
            free = std::min(free,e);
        }
        check(lo>1.94 && hi<2.02,"energy in front of it with 4 to 8 cells in one, 2 for a wall (as a slope down to "+std::to_string(free)+"), lowest",lo);
    }

    std::cout<<"on a current: the waves keep their action"<<std::endl;
    {
        // the wave number on the current u along the waves, by bisection
        const double om = 2.0*pi*f, cg = seastate_cg(om,k,h);
        auto on = [&](double u)
        {
        auto F = [&](double q) {return std::sqrt(9.81*q*std::tanh(q*h))+q*u-om;};
        double lo = 0.2*k, hi = k;
            while(F(hi)<0.0)
            hi *= 1.02;
            for(int it=0; it<60; ++it)
            {
            const double q = 0.5*(lo+hi);
            (F(q)>0.0 ? hi : lo) = q;
            }
        return lo;
        };
        {
        const int nx = 60, ny = 50, n = nx*ny;
        seastate_mildslope s(nx,ny,L/16.0,std::vector<double>(n,h),h);
        s.current(std::vector<float>(n,-1.5f),std::vector<float>(n,0.8f),std::vector<float>(n,0.2f),-1.5,double(0.8f),double(0.2f));
        const std::vector<double> th = {0.2,0.0,1.0,-1.2};
        s.solve(f,th,K,X,Y);
        double e = 0.0, g = 0.0;
            for(size_t r=0; r<th.size(); ++r)
            for(int c=0; c<n; ++c)
            {
            e = std::max(e,std::fabs(K[r][c]-1.0));
            g = std::max(g,std::hypot(X[r][c]-std::cos(th[r]),Y[r][c]-std::sin(th[r])));
            }
        check(e<1.0e-4,"the same current everywhere: the incident waves",e);
        check(g<0.02,"and their direction",g);
        }
        // a current that grows along x, in its own direction (the flow comes from below) or across (shear)
        for(int v=0; v<4; ++v)
        {
        const int cl = 16, nx = 8*cl, ny = 6*cl, n = nx*ny;
        const double U = v%2==0 ? 1.5 : -1.5, th = v<2 ? 0.0 : 0.5, ky = k*std::sin(th);
        std::vector<float> u(n,0.0f), w(n,0.0f), t(n,0.0f);
        double a = th, q = k;
            for(int it=0; it<200; ++it)
            {
            q = on(v<2 ? U*std::cos(a) : U*std::sin(a));
            a = 0.5*(a+std::asin(ky/q));
            }
            for(int i=0; i<nx; ++i)
            for(int j=0; j<ny; ++j)
            {
            double r = std::min(std::max(((i+0.5)/cl-1.0)/5.0,0.0),1.0);
            r = r*r*(3.0-2.0*r);
            (v<2 ? u : w)[i*ny+j] = float(U*r);
            t[i*ny+j] = float(th+r*(a-th));
            }
        seastate_mildslope s(nx,ny,L/cl,std::vector<double>(n,h),h,std::vector<double>(),true,true);
        s.current(u,w,t,0.0,0.0,th);
        s.solve(f,{th},K,X,Y);
        double e = 0.0, x = 0.0, y = 0.0;
            for(int i=13*cl/2; i<15*cl/2; ++i)
            for(int j=ny/2-4; j<ny/2+4; ++j)
            {
            e += K[0][i*ny+j]/(8.0*cl);
            x += X[0][i*ny+j];
            y += Y[0][i*ny+j];
            }
        const double sg = om-q*(v<2 ? U*std::cos(a) : U*std::sin(a)), ex = cg*std::cos(th)/om*sg/(seastate_cg(sg,q,h)*std::cos(a)+(v<2 ? U : 0.0));
        check(std::fabs(e/ex-1.0)<0.02,std::string(v<2 ? "along" : "shear")+(U>0.0 ? ", 1.5 m/s" : ", -1.5 m/s")+": K squared, exact "+std::to_string(ex),e);
        if(v>1)
        check(std::fabs(std::atan2(y,x)-a)<0.015,"   direction, exact "+std::to_string(a),std::atan2(y,x));
        }
    }

    for(int cu=0; cu<2; ++cu)
    {
    std::cout<<"one frequency on several ranks: a breakwater on a beach that go on beyond the sides"<<(cu==0 ? "" : ", a jet around its head")<<std::endl;
    {
        const int nx = 150, ny = 110;
        const double dx = L/14.0;
        std::vector<double> d(nx*ny), z(nx*ny);
        std::vector<float> w(nx*ny,0.0f);
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        {
        const double v = h-1.06*h*std::max(i-30.0,0.0)/(nx-30.0);
        const bool wall = i>=70 && i<74 && j<50;
        z[i*ny+j] = wall ? -v : v;
        d[i*ny+j] = wall || v<=0.0 ? 0.0 : v;
        if(v<3.0)
        w[i*ny+j] = 0.05f;
        }
        // a jet offshore around the head of the breakwater and back along it: not the gradient of a potential
        std::vector<float> cx(nx*ny), cy(nx*ny), ct(nx*ny,0.0f);
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        {
        const double a = (i-72.0)/20.0, b = (j-62.0)/10.0, g = std::exp(-a*a-b*b);
        cx[i*ny+j] = float(-1.2*g);
        cy[i*ny+j] = float(0.6*a*g);
        }
        const std::vector<double> th = {-0.4,0.0,0.5};
        field R[3];
        for(int size : {1,2,3,4,8})
        {
        mail o;
        std::vector<field> A(3*size);
        std::vector<double> r(size);
        std::vector<std::thread> t;
            for(int n=0; n<size; ++n)
            t.emplace_back([&,n]()
            {
                threads g(o,size,n);
                seastate_mildslope s(nx,ny,dx,d,h,z,true,true);
                s.share(&g);
                s.shore(1.0);
                s.loss(w,0.0);
                if(cu==1)
                s.current(cx,cy,ct,0.0,0.0,0.0);
                s.solve(f,th,A[3*n],A[3*n+1],A[3*n+2]);
                r[n] = s.residual;
            });
            for(std::thread &q : t)
            q.join();
        double e = 0.0;
            for(int v=0; v<3; ++v)
            {
                for(int n=1; n<size; ++n)
                for(size_t k=0; k<th.size(); ++k)
                for(int c=0; c<nx*ny; ++c)
                A[v][k][c] += A[3*n+v][k][c];
                if(size==1)
                R[v] = A[v];
                // the flux of the waves, where there are any
                for(size_t k=0; k<th.size(); ++k)
                for(int c=0; c<nx*ny; ++c)
                e = std::max(e,std::fabs(double(A[v][k][c])*(v ? A[0][k][c] : 1.0f)-double(R[v][k][c])*(v ? R[0][k][c] : 1.0f)));
            }
        if(size>1)
        check(e<1.0e-3 && r[0]<2.1e-5,std::to_string(size)+" ranks, largest difference to one of K squared and the flux",e);
        }
    }
    }

    std::cout<<"parts of the domain close to a resonance of their own: double precision where single is not enough"<<std::endl;
    {
        const int nx = 140;
        std::vector<double> d(nx*nx);
        for(int i=0; i<nx; ++i)
        for(int j=0; j<nx; ++j)
        d[i*nx+j] = std::hypot(i-70.3,j-66.1)<14.0 ? 0.0 : 4.0+3.0*std::sin(i*0.13)*std::cos(j*0.09);
        double r = 0.0;
        int nd = 0;
        for(int n=60; n<90; ++n)
        {
        seastate_mildslope s(nx,nx,3.5,d,4.0);
        s.solve(0.1+0.0002*n,{0.0},K,X,Y);
        r = std::max(r,s.residual);
        nd += s.doubles;
        }
        check(nd>0 && nd<5 && r<2.1e-5,"largest residual, "+std::to_string(nd)+" of 30 frequencies in double precision",r);
    }

    std::cout<<(nfail ? "FAILED: "+std::to_string(nfail) : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
