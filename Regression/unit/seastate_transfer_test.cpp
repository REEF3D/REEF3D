// Architect: Hans Bihs
// Unit test of the diffraction from an FNPF transfer function (A 718 3): src/seastate_transfer, with files written here
//
//   g++ -std=c++20 -O2 -I src Regression/unit/seastate_transfer_test.cpp src/seastate_transfer.cpp src/seastate_dispersion.cpp src/seastate_grid.cpp -o /tmp/seastate_transfer_test
//   /tmp/seastate_transfer_test
#include"seastate_grid.h"
#include"seastate_transfer.h"
#include"seastate_dispersion.h"
#include<algorithm>
#include<cmath>
#include<cstdint>
#include<cstdio>
#include<functional>
#include<iostream>
#include<string>
#include<vector>

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}

static const double pi = 3.14159265358979323846;
static const char *name = "/tmp/seastate_transfer_test.r3k";

struct setup
{
    int nx = 41, ny = 31, nf = 8, nd = 13;
    double x0 = 100.0, y0 = 50.0, dx = 10.0, dy = 10.0, alpha = 0.0, f0 = 0.055, df = 0.01, th0 = -30.0*pi/180.0, dth = 5.0*pi/180.0, h0 = 20.0;
};
typedef std::function<float(int,int,int,int)> fun;      // point a b, band n, direction k

static void write(const setup &s, const std::function<float(int,int)> &w, const fun &k2, const fun &th, int cut=0)
{
    std::FILE *o = std::fopen(name,"wb");
    const int32_t h[6] = {1,s.nx,s.ny,s.nf,s.nd,1};
    const double v[10] = {s.x0,s.y0,s.dx,s.dy,s.alpha,s.f0,s.df,s.th0,s.dth,s.h0}, r[2] = {s.x0,s.y0};
    std::fwrite("R3KT",1,4,o);
    std::fwrite(h,4,6,o);
    std::fwrite(v,8,10,o);
    std::fwrite(r,8,2,o);
    for(int a=0; a<s.nx-cut; ++a)
    for(int b=0; b<s.ny; ++b)
    {
    std::vector<float> q(1,w(a,b));
    for(int n=0; n<s.nf; ++n) for(int k=0; k<s.nd; ++k) q.push_back(k2(a,b,n,k));
    for(int n=0; n<s.nf; ++n) for(int k=0; k<s.nd; ++k) q.push_back(th(a,b,n,k));
    std::fwrite(q.data(),4,q.size(),o);
    }
    std::fclose(o);
}

// JONSWAP-like peak at fp, cos^2s around thm: energy E(l,m) and action density N
static void spectrum(const seastate_grid &g, double fp, double thm, double s, std::vector<double> &E, std::vector<float> &N)
{
    E.assign(g.nbin,0.0);
    N.assign(g.nbin,0.0f);
    for(int l=0; l<g.nsig; ++l)
    for(int m=0; m<g.ndir; ++m)
    {
    const double c = std::cos(0.5*(g.theta[m]-thm));
    E[g.bin(l,m)] = std::pow(g.f[l]/fp,-5.0)*std::exp(-1.25*std::pow(g.f[l]/fp,-4.0))*std::pow(c*c,s);
    N[g.bin(l,m)] = float(E[g.bin(l,m)]/g.sig[l]);
    }
}

struct sums {double m0 = 0.0, dir = 0.0;};
static sums total(const seastate_grid &g, const std::vector<float> &N, int l0=0, int l1=1<<30)
{
    sums r;
    double a = 0.0, b = 0.0;
    for(int l=std::max(l0,0); l<std::min(l1,g.nsig); ++l)
    for(int m=0; m<g.ndir; ++m)
    {
    const double e = g.sig[l]*double(N[g.bin(l,m)])*g.dth[m]*g.dsig[l];
    r.m0 += e;
    a += e*g.costh[m];
    b += e*g.sinth[m];
    }
    r.dir = std::atan2(b,a);
    return r;
}
// the action density of the waves K covers: the companion solution G where nothing happens to them
static std::vector<float> comp(const seastate_grid &g, const seastate_transfer &t, double f=1.0)
{
    std::vector<float> G(g.nbin);
    for(int l=0; l<g.nsig; ++l)
    for(int m=0; m<g.ndir; ++m)
    G[g.bin(l,m)] = float(f*t.covered[g.bin(l,m)]/g.sig[l]);
    return G;
}
static bool close(double a, double b, double rtol) {return std::fabs(a-b)<=rtol*std::fabs(b);}

int main()
{
    const setup s;
    const seastate_grid g(36,0.04,0.4,120);
    std::vector<double> E;
    std::vector<float> N, out;
    spectrum(g,0.08,0.0,40.0,E,N);
    std::string err;

    auto one = [](int,int) {return 1.0f;};
    auto along = [&](int,int,int,int k) {return float(s.th0+k*s.dth);};
    auto all = [](int,int) {return true;};
    auto none = [](int,int) {return false;};

    // faces of 25 m cells over a larger area than the box (100 .. 500 x 50 .. 350)
    std::vector<double> xf, yf;
    for(int i=0; i<=24; ++i) xf.push_back(25.0*i);
    for(int j=0; j<=16; ++j) yf.push_back(25.0*j);

    std::cout<<"the incident wave alone (|K| = 1, its own direction)"<<std::endl;
    write(s,one,[](int,int,int,int){return 1.0f;},along);
    seastate_transfer t;
    check(t.open(name,err) && t.nx==41 && t.nd==13 && t.xref.size()==1 && t.h0==20.0,"the file is read");
    check(t.map(xf,yf,all,none,err),"mapped on 25 m cells");
    t.incident(g,E);
    check(t.mk/t.mt>0.5 && t.mk/t.mt<1.0,"the band and the sector hold part of the energy ("+std::to_string(t.mk/t.mt)+")");
    t.merge(g,10,7,N.data(),comp(g,t).data(),N.data(),0.0,out);
    check(close(total(g,out).m0,total(g,N).m0,1.0e-5),"the energy is kept");
    check(std::fabs(total(g,out).dir-total(g,N).dir)<1.0e-3,"and the direction");
    check(t.covers(10,7) && !t.covers(1,7) && !t.covers(22,7),"cells outside the box are not touched");
    t.merge(g,1,7,N.data(),comp(g,t).data(),N.data(),0.0,out);
    check(out==N,"their spectrum is returned as it is");

    std::cout<<"a damped wave (|K|^2 = 0.25), turned by 40 deg"<<std::endl;
    write(s,one,[](int,int,int,int){return 0.25f;},[&](int,int,int,int k){return float(s.th0+k*s.dth+40.0*pi/180.0);});
    t.open(name,err);
    t.map(xf,yf,all,none,err);
    t.incident(g,E);
    t.merge(g,10,7,N.data(),comp(g,t).data(),N.data(),0.0,out);
    check(close(total(g,out).m0,t.mt-0.75*t.mk,1.0e-5),"energy: the share outside the band + 0.25 of the share inside");
    int lp = 0;
    while(g.f[lp]<0.08) ++lp;
    std::vector<double> E2;
    std::vector<float> N2;
    spectrum(g,0.08,0.0,400.0,E2,N2);           // all directions inside the sector
    t.incident(g,E2);
    t.merge(g,10,7,N2.data(),comp(g,t).data(),N2.data(),0.0,out);
    check(close(total(g,out,lp,lp+1).m0,0.25*total(g,N2,lp,lp+1).m0,1.0e-4),"the peak bin of a narrow sea: 0.25 of its energy");
    check(std::fabs(total(g,out,lp,lp+1).dir-40.0*pi/180.0)<1.0e-3,"and the local direction of K");
    check(close(total(g,out,30,36).m0,total(g,N2,30,36).m0,1.0e-7),"frequencies above the band stay with SEASTATE");

    std::cout<<"|K|^2 linear in x and y: means and bilinear values"<<std::endl;
    auto lin = [&](int a, int b, int, int) {return float(0.2+0.01*a+0.02*b);};
    auto exact = [&](double X, double Y) {return 0.2+0.01*(X-s.x0)/s.dx+0.02*(Y-s.y0)/s.dy;};
    write(s,one,lin,along);
    t.open(name,err);
    t.incident(g,E2);
    std::vector<double> xc, yc;                 // 40 m cells whose 16 points have the mean of the centre
    for(int i=0; i<=8; ++i) xc.push_back(95.0+40.0*i);
    for(int j=0; j<=6; ++j) yc.push_back(45.0+40.0*j);
    t.map(xc,yc,all,none,err);
    t.incident(g,E2);
    t.merge(g,4,3,N2.data(),comp(g,t).data(),N2.data(),0.0,out);
    check(close(total(g,out,lp,lp+1).m0/total(g,N2,lp,lp+1).m0,exact(95.0+180.0,45.0+140.0),1.0e-4),"40 m cells: the mean over the points in the cell");
    std::vector<double> xs, ys;                 // 4 m cells
    for(int i=0; i<=80; ++i) xs.push_back(150.0+4.0*i);
    for(int j=0; j<=60; ++j) ys.push_back(80.0+4.0*j);
    t.map(xs,ys,all,none,err);
    t.incident(g,E2);
    double e = 0.0;
    for(int i=0; i<80; i+=7)
    for(int j=0; j<60; j+=7)
    {
    t.merge(g,i,j,N2.data(),comp(g,t).data(),N2.data(),0.0,out);
    e = std::max(e,std::fabs(total(g,out,lp,lp+1).m0/total(g,N2,lp,lp+1).m0/exact(xs[i]+2.0,ys[j]+2.0)-1.0));
    }
    check(e<1.0e-4,"4 m cells: bilinear at the centre");

    std::cout<<"a box turned by 30 deg"<<std::endl;
    setup q;
    q.alpha = 30.0*pi/180.0;
    q.x0 = 300.0;
    q.y0 = 20.0;
    write(q,one,lin,along);
    t.open(name,err);
    t.map(xs,ys,all,none,err);
    t.incident(g,E2);
    e = 0.0;
    int nin = 0;
    for(int i=0; i<80; i+=3)
    for(int j=0; j<60; j+=3)
    {
    const double X = xs[i]+2.0-q.x0, Y = ys[j]+2.0-q.y0;
    const double u = (std::cos(q.alpha)*X+std::sin(q.alpha)*Y)/q.dx, v = (-std::sin(q.alpha)*X+std::cos(q.alpha)*Y)/q.dy;
    const bool in = u>=0.0 && v>=0.0 && u<=q.nx-1 && v<=q.ny-1;
        if(t.covers(i,j)!=in)
        e = 1.0;
        if(!in)
        continue;
    ++nin;
    t.merge(g,i,j,N2.data(),comp(g,t).data(),N2.data(),0.0,out);
    e = std::max(e,std::fabs(total(g,out,lp,lp+1).m0/total(g,N2,lp,lp+1).m0/(0.2+0.01*u+0.02*v)-1.0));
    }
    check(nin>50 && e<1.0e-4,"the cells in the box and their values ("+std::to_string(nin)+" cells)");

    std::cout<<"weight, land, breaking"<<std::endl;
    write(s,[](int a, int){return a<20 ? 0.0f : 0.5f;},[](int,int,int,int){return 0.25f;},along);
    t.open(name,err);
    t.map(xf,yf,all,none,err);
    t.incident(g,E);
    check(!t.covers(6,7),"weight 0: the cell stays with SEASTATE");
    t.merge(g,15,7,N.data(),comp(g,t).data(),N.data(),0.0,out);
    check(close(total(g,out).m0,t.mt-0.5*0.75*t.mk,1.0e-5),"weight 0.5: half of the change");
    write(s,one,[](int,int,int,int){return 4.0f;},along);
    t.open(name,err);
    t.map(xf,yf,[](int i, int){return i!=10;},none,err);
    t.incident(g,E);
    check(!t.covers(10,7) && t.covers(11,7),"a dry cell takes no part");
    const double hs = 4.0*std::sqrt(t.mt);
    t.merge(g,11,7,N.data(),comp(g,t).data(),N.data(),1.2*hs,out);
    check(close(4.0*std::sqrt(total(g,out).m0),1.2*hs,1.0e-5),"Hs limited by breaking");
    t.merge(g,11,7,N.data(),comp(g,t).data(),N.data(),0.0,out);
    check(4.0*std::sqrt(total(g,out).m0)>1.5*hs,"no limit without breaking");

    std::cout<<"the cells around the box"<<std::endl;
    write(s,one,lin,along);
    t.open(name,err);
    t.map(xs,ys,all,none,err);
    std::vector<double> xb, yb;                 // 4 m cells across the corner (100, 50)
    for(int i=0; i<=20; ++i) xb.push_back(62.0+4.0*i);
    for(int j=0; j<=20; ++j) yb.push_back(12.0+4.0*j);
    t.map(xb,yb,all,[](int i, int j){return i>=7 && j>=7;},err);
    t.incident(g,E2);
    check(!t.covers(8,15) && t.covers(9,15),"they are not corrected");
    check(!t.waves(g,2,15,out),"farther away: nothing");
    t.waves(g,8,15,out);
    check(close(total(g,out,lp,lp+1).m0/total(g,N2,lp,lp+1).m0,exact(100.0,yb[15]+2.0),1.0e-4),"beside the box: K at the nearest point of its edge");
    t.waves(g,7,8,out);
    check(close(total(g,out,lp,lp+1).m0/total(g,N2,lp,lp+1).m0,exact(100.0,50.0),1.0e-4),"and at its corner");

    std::cout<<"SEASTATE with less or more than the waves of K"<<std::endl;
    write(s,one,[](int,int,int,int){return 0.25f;},along);
    t.open(name,err);
    t.map(xf,yf,all,none,err);
    spectrum(g,0.08,0.0,400.0,E2,N2);
    t.incident(g,E2);
    t.merge(g,10,7,N2.data(),comp(g,t,2.0).data(),N2.data(),0.0,out);
    check(close(total(g,out,lp,lp+1).m0,0.25*1.05/2.05*total(g,N2,lp,lp+1).m0,1.0e-4),"half of the companion energy left in SEASTATE: half of K (with 5 % of the incident energy in the ratio)");
    t.merge(g,10,7,N2.data(),comp(g,t,0.5).data(),N2.data(),0.0,out);
    check(close(total(g,out,lp,lp+1).m0,0.75*total(g,N2,lp,lp+1).m0,1.0e-4),"twice the companion energy: K and the rest");
    t.merge(g,10,7,N2.data(),comp(g,t,0.0).data(),N2.data(),0.0,out);
    check(close(total(g,out,lp,lp+1).m0,1.25*total(g,N2,lp,lp+1).m0,1.0e-4),"no companion energy in the cell: K is added");
    check(t.inside(300.0,200.0) && !t.inside(99.0,200.0) && !t.inside(300.0,351.0),"the cells inside the box");

    std::cout<<"the loss in a shadow is that of its surroundings"<<std::endl;
    {
    // half of the box lit with 0.3 of the companion energy left (ice, friction), half without waves of SEASTATE
    const std::vector<float> Gl = comp(g,t), Z(g.nbin,0.0f);
    std::vector<float> Nl(g.nbin);
    for(int b=0; b<g.nbin; ++b)
    Nl[b] = 0.3f*Gl[b];
    const double full = [&]{t.merge(g,10,7,Gl.data(),Gl.data(),Gl.data(),0.0,out); return total(g,out,lp,lp+1).m0;}();
    const int ni = int(xf.size())-1, nj = int(yf.size())-1, jh = nj/2;
    double ya = 1.0e30, ye = -1.0e30, xa = 1.0e30, xe = -1.0e30;
    for(int i=0; i<ni; ++i)
    for(int j=0; j<nj; ++j)
    if(t.covers(i,j))
    {
    xa = std::min(xa,xf[i]); xe = std::max(xe,xf[i+1]); ya = std::min(ya,yf[j]); ye = std::max(ye,yf[j+1]);
    }
    int jd = nj-1;
    while(jd>jh && !t.covers(10,jd)) --jd;
    t.merge(g,10,jd,Z.data(),Z.data(),Z.data(),0.0,out);
    const double dark = total(g,out,lp,lp+1).m0;
        auto run = [&](double r)
        {
        for(int b=0; b<g.nbin; ++b)
        Nl[b] = float(r)*Gl[b];
        t.loss_start(g,xa,ya,xe,ye);
        for(int i=0; i<ni; ++i)
        for(int j=0; j<nj; ++j)
        if(t.covers(i,j))
        t.loss_add(g,i,j,(xf[i+1]-xf[i])*(yf[j+1]-yf[j]),j<jh ? Nl.data() : Z.data(),j<jh ? Gl.data() : Z.data());
        t.loss_finish(g);
        };
    run(1.0);
    t.merge(g,10,jd,Z.data(),Z.data(),Z.data(),0.0,out);
    check(close(total(g,out,lp,lp+1).m0,dark,1.0e-6),"no loss: K alone in the shadow");
    run(0.3);
    t.merge(g,10,jd,Z.data(),Z.data(),Z.data(),0.0,out);
    const double q = total(g,out,lp,lp+1).m0/dark;
    std::cout<<"        "<<q<<" of the energy left in the shadow, 0.3 in the lit half"<<std::endl;
    check(q>0.3 && q<0.4,"0.3 left in the lit half: 0.3 to 0.4 in the shadow");
    t.merge(g,10,2,Nl.data(),Gl.data(),Nl.data(),0.0,out);
    check(!t.covers(10,2) || close(total(g,out,lp,lp+1).m0,0.3*full,0.02),"0.3 in the lit half");
    }


    std::cout<<"other direction grids"<<std::endl;
    write(s,one,[](int,int,int,int){return 0.25f;},along);
    t.open(name,err);
    t.map(xf,yf,all,none,err);
    seastate_grid c(36,0.04,0.4,120);
    c.compact_sector(-60.0*pi/180.0,60.0*pi/180.0);
    spectrum(c,0.08,0.0,40.0,E,N);
    t.incident(c,E);
    t.merge(c,10,7,N.data(),comp(c,t).data(),N.data(),0.0,out);
    check(c.ndir<120 && close(total(c,out).m0,t.mt-0.75*t.mk,1.0e-5),"compact sector (A 717)");
    seastate_grid f(36,0.04,0.4,72);
    f.sector(-20.0*pi/180.0,20.0*pi/180.0,3);
    spectrum(f,0.08,0.0,40.0,E,N);
    t.incident(f,E);
    t.merge(f,10,7,N.data(),comp(f,t).data(),N.data(),0.0,out);
    check(!f.uniform && close(total(f,out).m0,t.mt-0.75*t.mk,1.0e-5),"fine sector (A 715)");
    std::fill(E.begin(),E.end(),0.0);
    t.incident(f,E);
    t.merge(f,10,7,N.data(),comp(f,t).data(),N.data(),0.0,out);
    check(out==N,"no incident energy: no change");

    std::cout<<"version 2: energy flux, water levels"<<std::endl;
    {
    // |K|^2 = 1.5, the flux 0.8 of one wave towards 20 deg; the second level 2.5, 0.4 towards 20 deg; depth 10 and 14 m
    auto write2 = [&](double z, float k2, double r, float d, bool land)
    {
        std::FILE *o = std::fopen(name,"wb");
        const int32_t h[6] = {2,s.nx,s.ny,s.nf,s.nd,1};
        const double v[12] = {s.x0,s.y0,s.dx,s.dy,s.alpha,s.f0,s.df,s.th0,s.dth,10.0+z,z,3.0+z}, q[2] = {s.x0,s.y0};
        std::fwrite("R3KT",1,4,o);
        std::fwrite(h,4,6,o);
        std::fwrite(v,8,12,o);
        std::fwrite(q,8,2,o);
        const size_t nc = size_t(s.nf)*s.nd;
        for(int a=0; a<s.nx; ++a)
        for(int b=0; b<s.ny; ++b)
        {
        std::vector<float> w = {land && b>=20 ? 0.0f : 1.0f,d};
        w.insert(w.end(),nc,k2);
        w.insert(w.end(),nc,float(r*std::cos(20.0*pi/180.0)));
        w.insert(w.end(),nc,float(r*std::sin(20.0*pi/180.0)));
        std::fwrite(w.data(),4,w.size(),o);
        }
        std::fclose(o);
    };
    // energy and flux vector over all directions
    auto flux = [&](const std::vector<float> &M, double &m0, double &fx, double &fy)
    {
        m0 = fx = fy = 0.0;
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        {
        const double e = g.sig[l]*double(M[g.bin(l,m)])*g.dth[m]*g.dsig[l];
        m0 += e; fx += e*g.costh[m]; fy += e*g.sinth[m];
        }
    };
    std::vector<double> Ein;
    std::vector<float> M;
    spectrum(g,0.08,0.0,40.0,Ein,N);
    double m0, fx, fy;

    seastate_transfer A, B, C;
    write2(0.0,1.5f,0.8,10.0f,true);
    check(A.open(name,err) && A.ver==2 && A.zlev==0.0 && A.hsmax==3.0 && A.map(xf,yf,all,none,err),"version 2 is read "+err);
    A.incident(g,Ein);
    check(std::fabs(A.depth(10,7)-10.0)<1.0e-4 && A.depth(0,0)<0.0,"the depth of the FNPF run");
    A.waves(g,10,7,M);
    flux(M,m0,fx,fy);
    check(close(m0,1.5*A.mk,1.0e-4) && close(std::hypot(fx,fy),0.8*m0,2.0e-3) && close(std::atan2(fy,fx),20.0*pi/180.0,1.0e-2),
          "energy and energy flux of a partly standing wave");

    write2(4.0,2.5f,0.4,14.0f,false);
    check(B.open(name,err) && B.map(xf,yf,all,none,err) && A.same(B),"a second level "+err);
    C.open(name,err);
    C.blend(A,B,0.25);
    C.incident(g,Ein);
    C.waves(g,10,7,M);
    flux(M,m0,fx,fy);
    check(C.zlev==1.0 && C.h0==11.0 && close(C.depth(10,7),11.0,1.0e-5) && close(m0,1.75*C.mk,1.0e-4)
          && close(std::hypot(fx,fy),(0.75*1.5*0.8+0.25*2.5*0.4)*C.mk,2.0e-3),"between the levels: energy and flux linear");
    check(!A.covers(10,12) && C.covers(10,12) && !C.whole(10,12) && C.whole(10,7),"dry at the lower level: the upper one with its share");
    C.waves(g,10,12,M);
    flux(M,m0,fx,fy);
    check(close(m0,2.5*C.mk,1.0e-4),"... with its own K");
    C.blend(A,B,0.0);
    C.incident(g,Ein);
    A.waves(g,10,7,M);
    std::vector<float> M2;
    C.waves(g,10,7,M2);
    check(M==M2,"at a level: the file of that level");
    setup s2 = s;
    s2.df = 0.011;
    write(s2,one,[](int,int,int,int){return 1.0f;},along);
    seastate_transfer F;
    F.open(name,err);
    check(!A.same(F),"other bands are not the same grid");
    }

    std::cout<<"on a current (A 718 4): absolute frequencies"<<std::endl;
    {
    // the incident waves alone. The same current everywhere leaves them in their bins; a current only in the cells moves the
    // energy to the intrinsic frequencies there, and none of it is lost
    write(s,one,[](int,int,int,int){return 1.0f;},along);
    const size_t nc = (xf.size()-1)*(yf.size()-1);
    for(int v=0; v<3; ++v)
    {
    const double U0 = v==0 ? -1.0 : 0.0, U = v==0 ? -1.0 : (v==1 ? -1.0 : 1.5);
    seastate_transfer A, B;
    A.open(name,err);
    B.open(name,err);
    A.map(xf,yf,all,none,err);
    B.map(xf,yf,all,none,err);
    A.flow(U0,0.0,std::vector<float>(nc,float(U)),std::vector<float>(nc,0.0f),std::vector<float>(nc,20.0f));
    std::vector<double> Ein(g.nbin);
    std::vector<float> a, b;
    spectrum(g,0.08,0.0,40.0,Ein,N);
    A.incident(g,Ein);
    B.incident(g,Ein);
    A.waves(g,10,7,a);
    B.waves(g,10,7,b);
    double ea = 0.0, eb = 0.0, sa = 0.0, sb = 0.0, d = 0.0;
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        {
        const double w = g.sig[l]*g.dsig[l]*g.dth[m], x = w*a[g.bin(l,m)], y = v==0 ? A.covered[g.bin(l,m)]*g.dsig[l]*g.dth[m] : w*b[g.bin(l,m)];
        ea += x;
        eb += y;
        // the exact intrinsic frequency of the waves of the bin, by its direction
        sa += x*g.sig[l];
        sb += v==0 ? y*g.sig[l] : y*seastate_intrinsic(g.sig[l],20.0,U*g.costh[m]);
        d = std::max(d,std::fabs(x-y));
        }
        if(v==0)
        check(close(ea,A.mk,1.0e-4) && close(sa/ea,sb/eb,0.01),"the same current everywhere: energy "+std::to_string(ea/A.mk)+", mean frequency "+std::to_string(sa/ea)+", of the incident waves "+std::to_string(sb/eb));
        else
        check(close(ea,eb,1.0e-3) && close(sa/ea,sb/eb,0.005),std::string(v==1 ? "against" : "with")+" a current: energy "+std::to_string(ea/eb)+", mean intrinsic frequency "+std::to_string(sa/ea)+", exact "+std::to_string(sb/eb));
    }
    }

    std::cout<<"broken files"<<std::endl;
    seastate_transfer bad;
    bool ok = bad.open("/tmp/seastate_transfer_test_none.r3k",err);
    check(!ok,"missing file: "+err);
    write(s,one,lin,along,1);
    ok = bad.open(name,err);
    check(!ok,"short file: "+err);
    std::remove(name);

    std::cout<<std::endl<<(nfail ? "FAILED: "+std::to_string(nfail) : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
