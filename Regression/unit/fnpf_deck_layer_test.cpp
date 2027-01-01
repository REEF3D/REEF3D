// Standalone check of the water layer on the deck of a body in FNPF (X 27: src/fnpf_deck_layer.cpp): no MPI, no solver.
// Build:  g++ -O2 -std=c++20 -I../../src fnpf_deck_layer_test.cpp ../../src/fnpf_deck_layer.cpp -o fnpf_deck_layer_test
// Run:    ./fnpf_deck_layer_test
// Checks: water at rest on a tilted deck and over a step in the deck stays at rest; water that runs in over the edge of a
// dry deck against the exact dam break, on three grids; the volume on the deck is what came in over the edges; water runs
// off a level deck; the state continues bitwise from a copy.
// Architect: Hans Bihs

#include"fnpf_deck_layer.h"
#include<cstdio>
#include<cmath>
#include<string>
#include<vector>

typedef fnpf_deck_layer layer;
static int nfail = 0, npass = 0;
static void check(bool ok, const std::string &what, double v)
{
    std::printf("%s  %s: %.4g\n",ok ? "ok    " : "FAILED",what.c_str(),v);
    if(ok) ++npass; else ++nfail;
}

int main()
{
    const double grav = 9.81;
    
    // at rest
    {
        const int nx=40, ny=20, n=nx*ny;
        std::vector<signed char> deck(n,1);
        std::vector<double> z(n,0.0), g(3*n,0.0);
        layer L;
        L.set(nx,ny,0.0,0.0,0.5,0.5,deck,z);
        std::vector<layer::state> out(L.rim().size());
        for(auto &s : out) s.wall = true;
        
        const double a = 0.05;
        std::vector<double> h0(n);
        for(int q=0; q<n; ++q)
        {
            g[3*q] = grav*sin(a); g[3*q+2] = grav*cos(a);
            double x[3]; L.cell_point(q,x);
            L.h[q] = h0[q] = 1.0 + tan(a)*(x[0]-10.0);
        }
        L.step(10.0,out,g);
        double e=0.0, m=0.0;
        for(int q=0; q<n; ++q) {e = std::max(e,fabs(L.h[q]-h0[q])); m = std::max(m,fabs(L.hu[q]));}
        check(e<1.0e-12 && m<1.0e-12,"tilted deck at rest, error of the depth (m)",e);
        
        for(int q=0; q<n; ++q)
        {
            z[q] = q%nx>=20 ? 0.4 : 0.0; g[3*q] = 0.0; g[3*q+2] = grav;
            L.h[q] = 1.0-z[q]; L.hu[q] = L.hv[q] = 0.0;
        }
        L.set(nx,ny,0.0,0.0,0.5,0.5,deck,z);
        L.step(10.0,out,g);
        e = 0.0;
        for(int q=0; q<n; ++q) e = std::max(e,fabs(L.h[q]-1.0+z[q]));
        check(e<1.0e-12,"step in the deck at rest, error of the depth (m)",e);
    }
    
    // 2 m of water outside, dry deck: the volume of the dam break after 2 s, 8/27 sqrt(g) H^1.5 t
    double err[3];
    for(int r=0; r<3; ++r)
    {
        const int nx = 100<<r;
        std::vector<signed char> deck(nx,1);
        std::vector<double> z(nx,0.0), g(3*nx,0.0);
        layer L;
        L.set(nx,1,0.0,0.0,30.0/nx,1.0,deck,z);
        std::vector<layer::state> out(L.rim().size());
        out[0].h = 2.0;
        for(int q=0; q<nx; ++q) g[3*q+2] = grav;
        L.step(2.0,out,g);
        const double ex = 8.0/27.0*sqrt(grav)*pow(2.0,1.5)*2.0;
        err[r] = L.volume()/ex-1.0;
        check(fabs(err[r])<(r==0 ? 0.06 : 0.02),"water in over the edge against the dam break, "+std::to_string(nx)+" cells, error",err[r]);
        check(fabs(L.volume()-L.inflow())<1.0e-10,"  volume on the deck less what came in (m3/m)",L.volume()-L.inflow());
    }
    
    // off a level deck of 30 x 20 m, and a restart
    {
        const int nx=30, ny=20, n=nx*ny;
        std::vector<signed char> deck(n,1);
        std::vector<double> z(n,0.0), g(3*n,0.0);
        layer L;
        L.set(nx,ny,0.0,0.0,1.0,1.0,deck,z);
        std::vector<layer::state> out(L.rim().size());
        for(int q=0; q<n; ++q) {g[3*q+2] = grav; L.h[q] = 2.0;}
        const double v0 = L.volume();
        L.step(2.0,out,g);
        
        layer M;
        M.set(nx,ny,0.0,0.0,1.0,1.0,deck,z);
        M.h = L.h; M.hu = L.hu; M.hv = L.hv;
        const double in0 = L.inflow();
        L.step(4.0,out,g);
        M.step(4.0,out,g);
        double r = 0.0;
        for(size_t e=0; e<L.rim().size(); ++e) r += L.rim_inflow(int(e));
        check(fabs(r-L.inflow()+in0)<1.0e-9*v0,"  the sum over the faces of the rim against the whole (m3)",r-L.inflow()+in0);
        check(L.volume()<0.3*v0,"off the deck in 6 s, the part that is left",L.volume()/v0);
        check(fabs(L.volume()-v0-L.inflow())<1.0e-9*v0,"  balance of the volume (m3)",L.volume()-v0-L.inflow());
        double e = 0.0;
        for(int q=0; q<n; ++q) e = std::max(e,fabs(L.h[q]-M.h[q])+fabs(L.hu[q]-M.hu[q])+fabs(L.hv[q]-M.hv[q]));
        check(e==0.0,"restart, difference",e);
    }
    
    std::printf("%d checks passed, %d failed\n",npass,nfail);
    return nfail>0;
}
