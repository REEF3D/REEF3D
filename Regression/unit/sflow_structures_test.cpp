// Unit test: the discharge laws of the hydraulic structures of SFLOW (A 238, src/sflow_structure_laws.h) and the tables
// of the subgrid bathymetry (A 237, src/sflow_subgrid_table.h).
//
//   c++ -std=c++20 -O2 -I ../../src sflow_structures_test.cpp -o sflow_structures_test && ./sflow_structures_test
//
// Covers:
//   - weir: 1.705 h^1.5, drowned from 2/3 on, the two meet with their slopes
//   - gate: free jet, drowned gate against its momentum balance, no jump where the flow leaves the gate
//   - all laws: q(z1,z2) = -q(z2,z1), growing with z1, falling with z2, zero for equal levels, continuous
//   - culvert: inlet control, outlet control against the energy balance of a full pipe, flap
//   - tables: volume against the sum over the raster, level its inverse, conveyance against the sum, dV/de the wet share
//
// Architect: Hans Bihs

#include "sflow_structure_laws.h"
#include "sflow_subgrid_table.h"

#include <cstdio>
#include <functional>
#include <random>

using namespace sflow_law;

static int fails = 0;
#define CHECK(c, ...) do { if(!(c)) { ++fails; std::printf("FAIL %s:%d: ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while(0)

static void shape(const char *name, const std::function<double(double,double)> &q, double lo, double hi, double jump)
{
    const int N = 400;
    const double d = (hi-lo)/N;

    for(int a=0; a<=N; ++a)
    for(int b=0; b<=N; ++b)
    {
        const double z1 = lo+a*d, z2 = lo+b*d, v = q(z1,z2);
        CHECK(std::isfinite(v),"%s: not finite at %g %g",name,z1,z2);
        CHECK(std::fabs(v+q(z2,z1))<1e-9,"%s: not antisymmetric at %g %g",name,z1,z2);
        CHECK(a!=b || std::fabs(v)<1e-9,"%s: flow at equal levels %g: %g",name,z1,v);
        if(a>b) CHECK(v>=-1e-9,"%s: flows uphill at %g %g",name,z1,z2);
        if(a<N) CHECK(q(z1+d,z2)-v>-1e-6*(1.0+std::fabs(v)),"%s: falls with z1 at %g %g: %g",name,z1,z2,q(z1+d,z2)-v);
        if(b<N) CHECK(q(z1,z2+d)-v<1e-6*(1.0+std::fabs(v)),"%s: grows with z2 at %g %g: %g",name,z1,z2,q(z1,z2+d)-v);
        CHECK(std::fabs(q(z1+1e-7,z2)-v)<jump,"%s: jumps at %g %g",name,z1,z2);
    }
}

int main()
{
    // weir
    CHECK(std::fabs(weir(3.0,0.0,2.0,1.0)-1.70494)<1e-4,"free weir %g",weir(3.0,0.0,2.0,1.0));
    CHECK(std::fabs(weir(3.0,2.8,2.0,1.0)-0.8*std::sqrt(2.0*g*0.2))<1e-12,"drowned weir");
    const double s1 = (weir(3.0,2.0+2.0/3.0+1e-4,2.0,1.0)-weir(3.0,2.0+2.0/3.0,2.0,1.0))/1e-4;
    CHECK(std::fabs(s1)<1e-2,"weir: a kink at 2/3: %g",s1);
    shape("weir",[](double a, double b){return weir(a,b,1.0,1.0);},0.0,4.0,1e-3);

    // gate: free, and drowned (momentum between the jet and the tailwater)
    CHECK(std::fabs(gate(5.0,0.0,0.0,1.0,0.61,1.0,1e20)-0.61*std::sqrt(2.0*g*(5.0-0.61)))<1e-2,"free gate");
    {
        const double h1 = 5.0, h2 = 3.4, d = 0.61+0.39*std::pow(3.4,-7.0);
        const double q = gate(h1,h2,0.0,1.0,0.61,1.0,1e20);
        const double y = h1-q*q/(2.0*g*d*d);
        CHECK(std::fabs(0.5*y*y+q*q/(g*d)-0.5*h2*h2-q*q/(g*h2))<1e-9,"drowned gate, momentum");
        CHECK(y>d && y<h2,"drowned gate, depth %g",y);

        // where the jet drowns: no jump (Newton iterates went from one side of it to the other and back)
        double jump = 0.0;
        for(double t=2.0; t<4.9; t+=1e-5)
        jump = std::max(jump,std::fabs(gate(h1,t,0.0,1.0,0.61,1.0,1e20)-gate(h1,t+1e-5,0.0,1.0,0.61,1.0,1e20)));
        CHECK(jump<1e-2,"drowning gate: a jump of %g",jump);
    }
    shape("gate",[](double a, double b){return gate(a,b,0.5,0.8,0.61,1.0,3.0);},0.0,4.5,1e-3);
    shape("deck",[](double a, double b){return deck(a,b,0.0,2.0,2.5,0.3,1.0);},2.01,4.0,1e-3);

    // culvert
    barrel c;
    c.box = true; c.D = 1.0; c.B = 2.0; c.z1 = 0.5; c.z2 = 0.4; c.L = 60.0; c.n = 0.02;
    {
        const double Q = c.Q(4.0,3.0), u = Q/2.0, R = 2.0/6.0;
        const double loss = u*u/(2.0*g)*(1.0+0.5+2.0*g*0.0004*60.0/std::pow(R,4.0/3.0));
        CHECK(std::fabs(loss-1.0)<1e-5,"full culvert: loss %g for a head of 1",loss);
        CHECK(c.Q(1.0,2.0)<0.0,"no flow back");
        barrel e = c;                               // short, smooth and steep: the inlet decides
        e.z2 = -1.0; e.L = 5.0; e.n = 0.01; e.ke = 0.0;
        CHECK(std::fabs(e.Q(0.7,-1.0)-0.95*1.705*2.0*std::pow(0.2,1.5))<1e-3,"inlet control %g",e.Q(0.7,-1.0));
        CHECK(std::fabs(e.Q(3.5,-1.0)-0.6*2.0*std::sqrt(2.0*g*2.5))<1e-3,"inlet orifice %g",e.Q(3.5,-1.0));
        c.flap = true;
        CHECK(c.Q(1.0,2.0)==0.0,"the flap leaks");
    }

    // culvert: the discharge grows with the level in front of it, also where the water passes half the height and the crown
    // (0.0025: with little water a higher tailwater can widen the flow in the barrel)
    for(int box=0; box<2; ++box)
    {
        barrel k;
        k.box = box==1; k.D = 1.0; k.B = 2.0; k.z1 = 0.2; k.z2 = 0.1; k.L = 70.0;

        for(double z2=0.0; z2<3.0; z2+=0.02)
        for(double z1=0.0; z1<3.0; z1+=0.002)
        {
            const double q = k.Q(z1,z2);
            CHECK(k.Q(z1+0.002,z2)-q>-1e-4,"culvert %d: falls with z1 at %g %g: %g",box,z1,z2,k.Q(z1+0.002,z2)-q);
            CHECK(k.Q(z1,z2+0.002)-q<2.5e-3,"culvert %d: grows with z2 at %g %g: %g",box,z1,z2,k.Q(z1,z2+0.002)-q);
            CHECK(std::fabs(k.Q(z1+1e-6,z2)-q)<1e-3*(1.0+std::fabs(q)),"culvert %d: jumps at %g %g",box,z1,z2);
        }
    }

    // tables
    std::mt19937 rng(1);
    std::uniform_real_distribution<double> U(-1.0,2.0);

    for(int N : {1,7,50,51,100,400})
    {
        sflow_subgrid_table t;
        std::vector<double> z(N);
        double mean = 0.0;
        for(double &q : z) {q = 100.0+U(rng); mean += q/N;}
        std::vector<double> s = z;
        t.add(s);

        CHECK(std::fabs(t.low(0)-*std::min_element(z.begin(),z.end()))<1e-12,"lowest level");
        CHECK(std::fabs(t.mean(0)-mean)<1e-9,"mean level");
        CHECK(std::fabs(t.volume(0,104.0)-(104.0-mean))<1e-9,"a wet cell: %g",t.volume(0,104.0)-(104.0-mean));

        for(double e=99.0; e<108.0; e+=0.0137)
        {
            double V = 0.0, C = 0.0;
            for(double q : z) {const double h = std::max(e-q,0.0); V += h/N; C += std::pow(h,5.0/3.0)/N;}
            // joined levels: bounded by the width of a group
            const double tol = N<=50 ? 1e-9 : 4e-3;
            CHECK(std::fabs(t.volume(0,e)-V)<tol,"N %d volume at %g: %g, %g",N,e,t.volume(0,e),V);
            CHECK(std::fabs(t.convey(0,e)-C)<1.5e-3*(1.0+C)+tol,"N %d conveyance at %g: %g, %g",N,e,t.convey(0,e),C);
            const double v = t.volume(0,e);
            if(v>0.0) CHECK(std::fabs(t.level(0,v)-e)<1e-9,"N %d level at %g: %g",N,e,t.level(0,v));
            if(v>0.0) CHECK(std::fabs((t.volume(0,e+1e-9)-v)/1e-9-t.share(0,e))<0.03,"N %d share at %g",N,e);
        }
    }

    std::printf(fails ? "%d checks failed\n" : "sflow_structures_test: all checks passed\n",fails);
    return fails!=0;
}
