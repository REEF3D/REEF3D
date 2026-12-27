// Standalone check of the sewer network of REEF3D::HYDRO (src/hydro_sewer*.{h,cpp}): no MPI, no REEF3D solver.
// Build:  g++ -O2 -std=c++20 -I../../src hydro_sewer_test.cpp ../../src/hydro_sewer*.cpp -o hydro_sewer_test
// Run:    ./hydro_sewer_test                       (in Regression/unit: reads hydro_sewer_{test,control}.inp and their _swmm.txt)
//         ./hydro_sewer_test run net.inp tend dt every > out.txt     heads and discharges of a network in the format of the reference
// Checks: 1 sections (width = dA/dh, split, critical depth), 2 the direct solver, 3 uniform flow against Manning,
// 4 free oscillation between two basins, 5 a pressurised surge in a blocked pipe against the exact shock, 6 water at
// rest, 7 critical outflow and an
// overloaded steep pipe, 8 filling, spilling and draining of a dry network, 9 weir, orifice, flap gate and openings to the
// surface,
// 9c to 9e pumps, outlets, control rules and dry weather patterns, 9i, 9j a fall from an outfall, 400 side
// pipes, 10 two networks against EPA SWMM 5.2 (reference files: hydro_sewer_swmm.py), 11 a city with 10000 pipes
// Architect: Hans Bihs
#include"hydro_sewer.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <sstream>
using namespace std;

static int fails=0;
#define CHECK(c,...) do{ const bool ok_=(c); printf(ok_?"ok:   ":"FAIL: "); printf(__VA_ARGS__); printf("\n"); if(!ok_) ++fails; }while(0)

typedef hydro_sewer HS;
typedef hydro_sewer_section SEC;

static HS::node nodeof(const char *id, double z, double A=1.167)
{ HS::node n; n.id=id; n.z=z; n.A=A; return n; }

static HS::node basin(const char *id, double z, double A)
{ HS::node n; n.id=id; n.z=z; n.type=HS::STORAGE; n.sh={0.0}; n.sa={A}; return n; }

static HS::node outfall(const char *id, double z, HS::stage_type s, double level=0.0)
{ HS::node n; n.id=id; n.z=z; n.type=HS::OUTFALL; n.stage=s; n.level=level; return n; }

static HS::link pipe(const char *id, int a, int b, double L, double za, double zb, double D, double n, double B=0.0)
{ HS::link l; l.id=id; l.a=a; l.b=b; l.L=L; l.za=za; l.zb=zb; l.n=n; l.sec.H=D; l.sec.B=B;
  l.sec.type = B>0.0 ? SEC::RECT_CLOSED : SEC::CIRCULAR; return l; }

static void start(HS &s)
{ string e; if(!s.ini(e)){ printf("FAIL: ini: %s\n",e.c_str()); exit(1);} }

static double normal_depth(const SEC &c, double Q, double n, double S)
{ double lo=0, hi=0.9*c.H; for(int k=0;k<80;++k){ double h=0.5*(lo+hi); (c.area(h)*pow(c.hydraulic_radius(h),2.0/3.0)*sqrt(S)/n<Q?lo:hi)=h; } return 0.5*(lo+hi); }

static int run(int argc, char **argv)
{
  if(argc<6) return 1;
  HS s; string e; vector<string> notes;
  if(!s.read_inp(argv[2],e,notes) || !s.ini(e)){ fprintf(stderr,"%s\n",e.c_str()); return 1; }
  for(auto &m : notes) fprintf(stderr,"note: %s\n",m.c_str());
  const double tend=atof(argv[3]), dt=atof(argv[4]), every=atof(argv[5]);
  if(argc>6) s.dx=atof(argv[6]), s.ini(e);
  if(argc>7) s.velocity_head=atoi(argv[7])!=0;
  printf("t"); for(auto &n : s.nodes) if(n.type!=HS::OUTFALL) printf(" %s",n.id.c_str());
  for(auto &l : s.links) printf(" %s",l.id.c_str()); printf("\n");
  double next=every;
  while(s.t<tend-1e-6){ s.step(dt);
    if(s.t>=next-1e-6){ next+=every; printf("%.0f",s.t);
      for(auto &n : s.nodes) if(n.type!=HS::OUTFALL) printf(" %.5f",n.eta-n.z);
      for(auto &l : s.links) printf(" %.5f",l.Q); printf("\n"); } }
  fprintf(stderr,"in %.3f out %.3f spill %.3f stored %.3f error %.2e m3, newton %d nested %d\n",s.Vin,s.Vout,s.Vspill,s.volume(),s.error(),s.worst_newton,s.nested);
  return 0;
}

int main(int argc, char **argv)
{
  if(argc>1 && !strcmp(argv[1],"run")) return run(argc,argv);

  // 1. sections
  { double ew=0, es=0; bool mono=true;
    for(int t=0;t<4;++t){ SEC c; c.type=(SEC::shape)t; c.H=0.8; c.B=1.1; c.s1=1.0; c.s2=0.5; double w1o=0,w2o=0;
      for(int k=1;k<120;++k){ double h=0.01*k+0.003, d=1e-6; ew=fmax(ew,fabs((c.area(h+d)-c.area(h-d))/(2*d)-c.width(h)));
        double a1,w1,a2,w2; c.split(h,a1,w1,a2,w2); es=fmax(es,fabs(a1-a2-c.area(h))+fabs(w1-w2-c.width(h)));
        if(w1<w1o-1e-12||w2<w2o-1e-12) mono=false; w1o=w1; w2o=w2; } }
    CHECK(ew<1e-5 && es<1e-12 && mono,"sections: width = dA/dh (%.1e), A = A1 - A2 (%.1e), W1 and W2 never decrease",ew,es);
    SEC r; r.type=SEC::RECT_OPEN; r.H=5; r.B=2; SEC c; c.H=0.6; double hc=c.critical(0.4);
    CHECK(fabs(r.critical(0.9)-0.6)<1e-8 && fabs(hc+0.5*c.area(hc)/c.width(hc)-0.4)<1e-8 && c.critical(5.0)>0.99*0.6 && c.critical(5.0)<=0.6,
          "critical depth: 2/3 E in a rectangle, E = h + A/2W in a circle, full pipe at a high head"); }

  // 1b. custom sections: a trapezoid that closes, given by its corners, and a diamond
  { SEC c; const bool ok=c.custom(0.8,{0,0.5,1},{0.5,1,0.5}); double ea=0,es=0,ew=0;
    for(int k=1;k<100;++k){ double h=0.01*k+0.003,y=fmin(h,0.8),b=y<=0.4?0.4+y:0.8-(y-0.4),A=y<=0.4?0.5*(0.4+b)*y:0.24+0.5*(0.8+b)*(y-0.4); ea=fmax(ea,fabs(c.area(h)-A)+fabs(c.width(h)-(h<0.8?b:0)));
      double P=0.4+2*y*sqrt(1.25)+(h>=0.8?0.4:0); ea=fmax(ea,fabs(c.hydraulic_radius(h)-A/P)); double a1,w1,a2,w2; c.split(h,a1,w1,a2,w2); es=fmax(es,fabs(a1-a2-A)+fabs(w1-w2-c.width(h))); }
    SEC d; d.custom(1,{0,0.5,1},{0,1,0}); double yc=d.critical(0.3125); ew=fabs(yc-0.25);      // triangle: E = 5/4 h
    SEC e; const bool no=e.custom(1,{0,0.5,0.4},{0,1,0})||e.custom(1,{0,0.5},{0,-1})||e.custom(1,{0,1},{0,0});
    CHECK(ok&&!no&&ea<1e-12&&es<1e-12&&ew<1e-8,"custom section: area, width, hydraulic radius (%.1e), split (%.1e), critical depth of a triangle (%.1e), bad curves refused",ea,es,ew); }

  // 2. direct solver on random graphs with loops, unsymmetric values
  { mt19937 g(7); double worst=0; int fill=0,ne=0;
    for(int c=0;c<20;++c){ int n=60; vector<pair<int,int>> e; for(int i=1;i<n;++i) e.push_back({i,(int)(g()%i)});
      for(int k=0;k<15;++k){ int a=g()%n,b=g()%n; if(a!=b) e.push_back({a,b}); }
      hydro_sewer_lu lu; lu.pattern(n,e); vector<vector<double>> A(n,vector<double>(n,0.0)); uniform_real_distribution<double> U(0,1);
      lu.clear(); for(size_t k=0;k<e.size();++k){ double p=U(g),q=U(g); int a=e[k].first,b=e[k].second;
        lu.add(k,a,-p); lu.add(k,b,-q); A[a][b]-=p; A[b][a]-=q; A[a][a]+=q; A[b][b]+=p; }   // columns sum to zero: M-matrix
      for(int i=0;i<n;++i) A[i][i]+=0.05; for(int i=0;i<n;++i) lu.add_diag(i,A[i][i]);
      vector<double> x(n),b(n,0.0); for(auto &v:x) v=U(g); for(int i=0;i<n;++i) for(int j=0;j<n;++j) b[i]+=A[i][j]*x[j];
      lu.solve(b); for(int i=0;i<n;++i) worst=fmax(worst,fabs(b[i]-x[i])); fill+=lu.entries(); ne+=e.size(); }
    CHECK(worst<1e-11,"direct solver: error %.1e, %d entries for %d edges",worst,fill,ne); }

  // 3. uniform flow, 1 km of pipe in 10 reaches with manholes, mild and steep
  { double worst=0, wn=0, me=0;
    for(double S : {0.001,0.004,0.03}) for(double fr : {0.05,0.4,0.85}){
      HS s; const double D=0.6,n=0.013; const int M=10; string id[M+1];
      for(int k=0;k<=M;++k){ double z=10-100.0*S*k; s.nodes.push_back(k<M?nodeof("n",z):outfall("o",z,HS::NORMAL)); }
      for(int k=0;k<M;++k) s.links.push_back(pipe("p",k,k+1,100,10-100.0*S*k,10-100.0*S*(k+1),D,n));
      SEC c=s.links[0].sec; double Qf=c.area(D)*pow(D/4,2.0/3.0)*sqrt(S)/n, Q=fr*Qf, hn=normal_depth(c,Q,n,S);
      s.nodes[0].q=Q; start(s); for(int k=0;k<6000;++k) s.step(2.0);
      worst=fmax(worst,fabs(s.pipe_depth(4,0.5)-hn)/hn); wn=fmax(wn,fabs(s.nodes[5].eta-s.nodes[5].z-hn)/hn); me=fmax(me,fabs(s.error())/s.Vin);
      if(fabs(s.links[5].Q-Q)>1e-6*Q) worst=1; }
    CHECK(worst<0.01 && wn<0.01,"uniform flow: depth in the pipe within %.2f %%, in the manholes within %.2f %% of Manning (S 0.001 to 0.03, 5 to 85 %% of full)",100*worst,100*wn);
    CHECK(me<1e-10,"uniform flow: volume error %.1e of the inflow",me); }

  // 4. free oscillation of two basins over a full pipe: w^2 = g A_p/L (1/A1 + 1/A2)
  { const double L=200,D=1,A1=20,A2=40,Ap=0.25*M_PI; const double w=sqrt(9.81*Ap/L*(1/A1+1/A2)), T=2*M_PI/w;
    double per[2],amp[2]; const double dt=T/200;
    for(int m=0;m<2;++m){ HS s; s.nodes={basin("a",0,A1),basin("b",0,A2)}; s.nodes[0].h0=5.002; s.nodes[1].h0=4.999;
      s.links={pipe("p",0,1,L,0,0,D,1e-7)}; s.theta=m?0.5:1.0; start(s); double eo=0.002,tz=-1; int nz=0; double t0=0; double pk=0;
      while(nz<9){ double tt=s.t; s.step(dt); double e=s.nodes[0].eta-5.0; if(eo*e<0){ tz=tt+dt*eo/(eo-e); if(nz==0) t0=tz; ++nz; } eo=e; if(nz==8) pk=fmax(pk,fabs(e)); }
      per[m]=(tz-t0)/4; amp[m]=pk/0.002; }
    const double ex=exp(-0.5*w*w*dt*4*T);      // backward Euler: rate w^2 dt/2, the peak after 4 periods
    CHECK(fabs(per[1]/T-1)<0.002 && fabs(amp[1]-1)<0.01,"oscillation, theta 0.5: period %.2f s (%.2f s), amplitude after 4 periods %.3f",per[1],T,amp[1]);
    CHECK(fabs(per[0]/T-1)<0.005 && fabs(amp[0]/ex-1)<0.02,"oscillation, theta 1: period %.2f s, amplitude %.3f (first order damping: %.3f)",per[0],amp[0],ex); }

  // 5. blocked pipe: the flow (h1, u1) fills the section, a surge runs back with w = A1 u1/(A - A1); its head from the momentum
  { const double B=1,D=1,h1=0.8,u1=1.5; double ew=0,eh=0;
    const double w=h1*u1/(D-h1), H=(h1*(u1+w)*u1/9.81 + 0.5*h1*h1)/D + 0.5*D;
    { HS s; s.dx=2; s.nodes={nodeof("a",0,0.01),nodeof("b",0,0.01),outfall("o",0,HS::FIXED,h1)};
      s.links={pipe("p",0,1,400,0,0,D,1e-6,B),pipe("q",1,2,2,0,0,D,1e-6,B)}; s.nodes[0].q=h1*u1*B; start(s); s.set_level(h1);
      for(int k=0;k<8000;++k) s.step(1.0);
      s.links[1].gate=true; s.nodes[2].level=50; double t1=0,t2=0,m=0; int c=0; const double te=s.t+100;
      auto passed=[&](double x){ return s.pipe_depth(0,x)>0.5*(h1+D); };
      while(t2==0 && s.t<te){ s.step(0.05); if(!t1 && passed(0.75)) t1=s.t; if(!t2 && passed(0.25)) t2=s.t; if(t1){ m+=s.nodes[1].eta; ++c; } }
      ew=200/(t2-t1); eh=m/c; }
    CHECK(fabs(ew/w-1)<0.01 && fabs(eh/H-1)<0.05,"pressurised surge: speed %.3f m/s (exact %.3f), mean head behind it %.3f m (exact %.3f)",ew,w,eh,H); }

  // 6. water at rest over drop manholes, half full, full and dry pipes
  { HS s; s.nodes={nodeof("a",0),nodeof("b",-1),nodeof("c",0.5),basin("d",-2,30),nodeof("e",2)};
    s.links={pipe("1",0,1,83,0.1,-0.4,0.5,0.013),pipe("2",1,2,47,-1,0.5,0.8,0.013),pipe("3",3,1,120,-2,-1,0.6,0.013),pipe("4",4,2,60,2,0.6,0.4,0.013,0.7)};
    start(s); s.set_level(0.75); double V=s.volume(),um=0; for(int k=0;k<500;++k){ s.step(7.0); for(auto &l:s.links) um=fmax(um,fabs(l.u)); }
    CHECK(um<1e-9 && fabs(s.volume()-V)<1e-9,"water at rest: velocity %.1e m/s, volume change %.1e m3",um,s.volume()-V); }

  // 7. outflow of a basin through a short horizontal rectangular pipe with a free end: critical, Q = B (2/3)^1.5 g^0.5 E^1.5
  { HS s; s.dx=5; s.nodes={basin("a",0,1e6),outfall("o",0,HS::FREE)}; s.nodes[0].h0=0.8; s.links={pipe("p",0,1,5,0,0,2,1e-6,1.5)};
    start(s); for(int k=0;k<4000;++k) s.step(0.25); double Q=1.5*pow(2.0/3.0*0.8,1.5)*sqrt(9.81);
    CHECK(fabs(s.links[0].Q/Q-1)<0.02,"free outfall: %.4f m3/s, critical flow %.4f m3/s",s.links[0].Q,Q); }

  // 7b. steep pipe (300 m, D 0.6 m, full at 0.663 m3/s) with a free outfall, free surface and overloaded: the depth at the
  //     manhole from the steady momentum equation integrated upstream from the critical depth, with inlet control in the first case
  { const double L=300,D=0.6,n=0.013,S=3.5/300; SEC c; c.H=D; double e[2],h[2],ex[2]; const double q[2]={0.3,0.76};
    for(int m=0;m<2;++m){ HS s; const double Q=q[m]; s.nodes={nodeof("a",3.5),outfall("o",0,HS::FREE)}; s.links={pipe("p",0,1,L,3.5,0,D,n)}; s.nodes[0].q=Q; start(s);
      for(int k=0;k<7200;++k) s.step(1.0);
      h[m]=s.nodes[0].eta-3.5;
      double lo=1e-3,hi=D*(1-1e-9); for(int k=0;k<100;++k){ double y=0.5*(lo+hi),A=c.area(y); (Q*Q*c.width(y)/(9.81*A*A*A)>1?lo:hi)=y; }
      if(m==0) ex[m]=hi+0.5*c.area(hi)/c.width(hi);      // steep: critical energy head at the inlet
      else { double y=hi*1.0005; for(double x=0;x<L;){ double A=c.area(y),R=c.hydraulic_radius(y),Sf=pow(n*Q/(A*pow(R,2.0/3.0)),2),F=Q*Q*c.width(y)/(9.81*A*A*A);
          double dh=(Sf-S)/(1-fmin(F,0.9999)), st=fmin(fmin(0.05,L-x)+1e-12,y<D?2e-4/fabs(dh):1.0); y+=dh*st; x+=st; }
        ex[m]=y+0.5*pow(Q/c.area(y),2)/9.81; }
      e[m]=h[m]-ex[m]; }
    CHECK(fabs(e[0])<0.005 && fabs(e[1])<0.08,"steep pipe: manhole depth %.3f m (theory %.3f), overloaded %.3f m (theory %.3f)",h[0],ex[0],h[1],ex[1]); }

  // 7c. a rising pipe (28.3 m, D 0.6 m, 1.78 m up) with a free fall at its upper end: full on most of its length, so the outflow has
  //     to follow the head within a step. Q for the level 1.95 m of the basin from the steady water surface equation: 0.0389 m3/s
  { double lo=1e9,hi=0,jump=0; for(double dt : {0.1,1.0,5.0}){ HS s; s.dx=2; s.nodes={basin("a",0,1e6),nodeof("b",0.02),outfall("o",-1,HS::FREE)}; s.nodes[0].h0=1.95; s.nodes[1].ground=6;
      s.links={pipe("p",0,1,28.3,0,1.78,0.6,0.013),pipe("q",1,2,50,0.02,-1,0.6,0.013)}; start(s); double q=0; while(s.t<900){ s.step(dt); if(s.t>600){ q=s.links[0].Q; lo=fmin(lo,q); hi=fmax(hi,q); jump=fmax(jump,fabs(s.links[1].Q-q)); } } }
    CHECK(lo>0.0389*0.97&&hi<0.0389*1.03&&hi-lo<2e-4,"rising pipe with a fall at its upper end: %.4f to %.4f m3/s with steps of 0.1 to 5 s (theory 0.0389)",lo,hi); }

  // 8a. films of water: 200 dry pipes, steep and flat, get a trickle (the iteration must not jump at the dry edge)
  { HS s; mt19937 g(5); uniform_real_distribution<double> U(0,1); double z=0; s.nodes.push_back(outfall("o",0,HS::FREE));
    for(int k=1;k<=200;++k){ z+=0.05+(k%3)*U(g); s.nodes.push_back(nodeof("n",z)); s.nodes[k].ground=z+3; s.nodes[k].q=1e-9*pow(10,3*U(g)); s.links.push_back(pipe("p",k,k-1,20+60*U(g),z,s.nodes[k-1].z+(k%4==0?0.04:0),0.2+0.4*U(g),0.013)); }
    s.nodes.push_back(basin("s",z-0.5,4e4)); s.links.push_back(pipe("p",201,200,50,z-0.5,z,0.6,0.013)); s.nodes[201].q=1e-3; start(s); for(int k=0;k<2000;++k) s.step(1.0);
    CHECK(s.halved==0&&s.converged&&fabs(s.error())<1e-10,"films of water on dry pipes: no step divided (%d), %d nested iterations, volume error %.1e m3",s.halved,s.nested,s.error()); }

  // 8. a dry network fills, runs under pressure, spills and drains again; long steps
  { bool pos=true; double me=0; double Vs=0,left=0; int nest=0; bool conv=true;
    for(double dt : {1.0,5.0,30.0}) for(double th : {1.0,0.6}){ HS s; s.dtmax=30; s.theta=th;
      s.nodes={nodeof("a",3),nodeof("b",2),nodeof("c",1),nodeof("d",1.6),outfall("o",0,HS::FREE)};
      for(auto &n:s.nodes) n.ground=n.z+2.5;
      s.links={pipe("1",0,1,100,3,2.3,0.4,0.013),pipe("2",1,2,150,2,1,0.5,0.013),pipe("3",3,2,80,1.6,1.2,0.3,0.013),pipe("4",2,4,60,1,0.2,0.4,0.013),pipe("5",0,3,120,3.1,1.6,0.3,0.013)};
      start(s); for(double t=0;t<40000;t+=dt){ double f=t<1800?1.0:0.0; s.nodes[0].q=0.25*f; s.nodes[1].q=0.2*f; s.nodes[3].q=t<2400?0.15:-0.01; s.step(dt); if(s.volume()<-1e-9) pos=false; }
      me=fmax(me,fabs(s.error())); Vs=fmax(Vs,s.Vspill); left=fmax(left,s.volume()); nest+=s.nested; conv&=s.converged; }
    CHECK(pos && conv && me<1e-7,"filling, spilling (%.0f m3), draining to %.3f m3 with steps of 0.5 to 30 s: volume error %.1e m3 (nested iteration in %d steps)",Vs,left,me,nest); }

  // 9. structures
  { HS s; s.nodes={basin("a",0,1e7),basin("b",0,1e7),basin("c",0,1e7),basin("d",0,1e7)}; s.nodes[0].h0=2; s.nodes[1].h0=1; s.nodes[2].h0=0.5; s.nodes[3].h0=1.4;
    HS::link w; w.id="w"; w.type=HS::WEIR; w.a=0; w.b=2; w.za=w.zb=1.7; w.cd=1.84; w.width=3; w.sec.H=1; w.sec.B=3;
    HS::link o; o.id="o"; o.type=HS::ORIFICE; o.a=0; o.b=1; o.za=o.zb=0.2; o.cd=0.6; o.sec.H=0.4;
    HS::link d=w; d.id="d"; d.b=1; d.za=d.zb=0.6; HS::link f=o; f.id="f"; f.a=1; f.b=3; f.gate=true;
    s.links={w,o,d,f,pipe("p",2,3,8,0,0,0.4,0.013)}; s.links[4].gate=true; start(s); for(int k=0;k<50;++k) s.step(1.0);
    double Qw=1.84*3*pow(0.3,1.5), Qo=0.6*M_PI*0.04*sqrt(2*9.81*1.0), Qd=1.84*3*pow(1.4,1.5)*pow(1-pow(0.4/1.4,1.5),0.385);
    CHECK(fabs(s.links[0].Q/Qw-1)<1e-3 && fabs(s.links[1].Q/Qo-1)<1e-3 && fabs(s.links[2].Q/Qd-1)<1e-3,"weir, drowned orifice, drowned weir: %.4f %.4f %.4f m3/s (%.4f %.4f %.4f)",s.links[0].Q,s.links[1].Q,s.links[2].Q,Qw,Qo,Qd);
    CHECK(s.links[3].Q==0.0 && s.links[4].Q==0.0,"flap gates shut against the higher water (orifice and pipe)"); }

  // 9b. openings to the surface: free weir and orifice, a 1 m2 cell and a manhole that level out with steps far longer than
  //     their response, a cover thrown off by the pressure under it, the state for checkpoints
  { HS s; HS::node a; a.id="s"; a.type=HS::SURFACE; HS::node j=nodeof("j",-3); s.nodes={a,j,outfall("o",-4,HS::FREE)};
    HS::link o; o.id="g"; o.type=HS::OPENING; o.a=0; o.b=1; o.width=1.2; o.area=0.09; o.cw=0.54; o.cd=0.6; s.links={o,pipe("p",1,2,20,-3,-4,0.8,0.013)};
    start(s); double q[2],ex[2]; const double h[2]={0.03,0.5};
    for(int m=0;m<2;++m){ for(int k=0;k<200;++k){ s.set_surface(0,1e5,0,1e5*h[m]); s.step(1.0); } q[m]=s.links[0].Q; }
    ex[0]=2.0/3.0*0.54*1.2*sqrt(2*9.81)*pow(h[0],1.5); ex[1]=0.6*0.09*sqrt(2*9.81*h[1]);
    CHECK(fabs(q[0]/ex[0]-1)<1e-3&&fabs(q[1]/ex[1]-1)<1e-3,"gully: %.4f m3/s as a weir (%.4f), %.4f m3/s as an orifice (%.4f)",q[0],ex[0],q[1],ex[1]);
    CHECK(fabs(s.error())<1e-8*s.Vsurf,"gully: volume error %.1e m3 of %.0f m3 from the surface",s.error(),s.Vsurf); }
  { HS s; HS::node a; a.id="s"; a.type=HS::SURFACE; HS::node j=nodeof("j",-0.5); s.nodes={a,j};
    HS::link o; o.id="m"; o.type=HS::OPENING; o.a=0; o.b=1; o.width=1.885; o.area=0.283; o.cw=0.54; o.cd=0.6; s.links={o};
    start(s); s.set_surface(0,1.0,0,1.2+0.71); const double V=s.volume()+s.surface_volume(0); double sw=0,lo=1e9; double e0=0,e1=0; int turn=0;
    for(int k=0;k<60;++k){ s.step(2.0); e0=s.nodes[0].eta; e1=s.nodes[1].eta; lo=fmin(lo,s.surface_volume(0)); if(e0-e1<-1e-9) ++turn; }
    sw=s.volume()+s.surface_volume(0)-V;
    CHECK(turn==0&&fabs(e0-e1)<2e-3&&fabs(sw)<1e-9&&lo>=0,"a 1 m2 cell and a manhole level out with steps of 2 s: %.4f and %.4f m, no overshoot, volume change %.1e m3",e0,e1,sw); }
  { HS s; HS::node a; a.id="s"; a.type=HS::SURFACE; HS::node j=nodeof("j",-1); s.nodes={a,j,nodeof("k",-1)};
    HS::link o; o.id="m"; o.type=HS::OPENING; o.a=0; o.b=1; o.width=1.885; o.area=0.283; o.cw=0.54; o.cd=0.6; o.lid=0.21; o.shut=true;
    s.links={o,pipe("p",1,2,10,-1,-1,0.3,0.013)}; start(s); s.nodes[2].q=0.02; double top=0; while(s.links[0].shut&&s.t<1000){ s.set_surface(0,100,0,0); s.step(0.5); if(s.links[0].shut) top=s.nodes[1].eta; }
    CHECK(s.t<1000&&top>0.18&&top<=0.215,"a cover of 60 kg is thrown off at %.3f m of water above the rim (0.21 m)",top);
    vector<double> st; s.get_state(st); HS r; r.nodes=s.nodes; r.links=s.links; start(r); bool ok=r.set_state(st); r.nodes[2].q=s.nodes[2].q=0.03; for(int k=0;k<50;++k){ r.step(0.5); s.step(0.5); }
    CHECK(ok&&r.nodes[1].eta==s.nodes[1].eta&&r.volume()==s.volume()&&r.links[1].Q==s.links[1].Q,"a restart from the saved state is bitwise"); }

  // 9c. pumps: the cycle of a wet well between its levels, the working point on a head curve, all the inflow, no more than there is
  { HS s; const double A=6,qi=0.02,qp=0.05,on=1.5,off=0.5; s.nodes={basin("w",0,A),basin("u",5,1e7)}; s.nodes[0].q=qi; HS::link p; p.id="p"; p.type=HS::PUMP; p.a=0; p.b=1; p.law=HS::DEPTH; p.cx={0,4}; p.cy={qp,qp}; p.on=on; p.off=off; p.setting=0;
    s.links={p}; start(s); vector<double> go; double hi=0,lo=9; double so=0; while(s.t<3000){ s.step(0.5); if(s.links[0].setting>so) go.push_back(s.t); so=s.links[0].setting; if(s.t>500){ hi=fmax(hi,s.nodes[0].eta); lo=fmin(lo,s.nodes[0].eta); } }
    const double T=A*(on-off)/qi+A*(on-off)/(qp-qi), t=(go.back()-go[0])/(go.size()-1);
    CHECK(fabs(t/T-1)<0.01&&fabs(hi-on)<0.01&&fabs(lo-off)<0.01&&fabs(s.error())<1e-10,"pumping station: cycle %.1f s (%.1f s) between %.3f and %.3f m, volume error %.1e m3",t,T,lo,hi,s.error()); }
  { HS s; s.nodes={basin("a",0,1e7),nodeof("b",3),basin("c",4,1e7),nodeof("d",0),nodeof("e",-1)}; s.nodes[0].h0=1; s.nodes[2].h0=2; s.nodes[1].ground=30; s.nodes[3].q=0.013; s.nodes[4].q=0.004;
    HS::link p; p.id="p"; p.type=HS::PUMP; p.a=0; p.b=1; p.law=HS::LIFT; p.cx={0,4,10}; p.cy={0.08,0.06,0}; HS::link i=p; i.id="i"; i.a=3; i.b=2; i.law=HS::ALL; i.cx=i.cy={}; HS::link f=i; f.id="f"; f.a=4; f.law=HS::DEPTH_STEP; f.cx={0.5,2}; f.cy={0.03,0.05}; HS::link g=f; g.id="g";
    s.links={p,pipe("q",1,2,300,3,4,0.2,0.013),i,f,g}; start(s); for(int k=0;k<4000;++k) s.step(1.0);
    // pump: Q(H), pipe: H = 5 + friction + exit velocity head of the full pipe (velocity head at its entrance)
    SEC c; c.H=0.2; double A=c.area(0.2),lo=0,hi=0.06; for(int k=0;k<60;++k){ double Q=0.5*(lo+hi),H=5+300*pow(0.013*Q/(A*pow(0.05,2.0/3.0)),2)+Q*Q/(2*9.81*A*A); double qh=H<4?0.08-0.005*H:0.06-0.01*(H-4); (Q<qh?lo:hi)=Q; }
    CHECK(fabs(s.links[0].Q/lo-1)<0.005,"pump on a head curve against a pipe: %.4f m3/s (%.4f)",s.links[0].Q,lo);
    CHECK(fabs(s.links[2].Q-0.013)<1e-9&&fabs(s.links[3].Q+s.links[4].Q-0.004)<1e-9&&s.nodes[4].eta<-1+0.02&&fabs(s.error())<1e-12*s.volume(),"pump without a curve takes the inflow, two pumps no more than the water that arrives: %.4f and %.4f m3/s",s.links[2].Q,s.links[3].Q+s.links[4].Q); }

  // 9d. outlets: rating curve over the depth and over the head difference, against a flap, Q = c H^e, a basin emptied at a constant rate
  { HS s; s.nodes={basin("a",0,1e9),basin("b",-1,1e9),basin("c",0,1e9),basin("d",3,20),outfall("o",0,HS::FREE)}; s.nodes[0].h0=1.7; s.nodes[1].h0=2; s.nodes[2].h0=2.1; s.nodes[3].h0=2;
    HS::link d; d.id="d"; d.type=HS::OUTLET; d.a=0; d.b=1; d.za=0.5; d.law=HS::DEPTH; d.cx={0,1,2}; d.cy={0,0.03,0.09}; HS::link h=d; h.law=HS::HEAD; HS::link r=d; r.b=2; r.law=HS::HEAD; r.gate=true; HS::link n=r; n.gate=false; HS::link w=d; w.cx=w.cy={}; w.cd=1.2; w.cw=1.5; HS::link k=d; k.a=3; k.b=4; k.za=3; k.cx={0,10}; k.cy={0.01,0.01};
    s.links={d,h,r,n,w,k}; start(s); double te=0; double sum=0; while(s.t<6000){ s.step(2.0); if(!te&&s.nodes[3].eta<3.02) te=s.t; if(s.t<100) sum=s.links[5].Q; }
    double q0=0.03+0.06*0.2,q1=0.03*0.7,q3=0.03*0.4,q4=1.2*pow(1.2,1.5);
    CHECK(fabs(s.links[0].Q/q0-1)<2e-3&&fabs(s.links[1].Q/q1-1)<2e-3&&s.links[2].Q==0&&fabs(s.links[3].Q/-q3-1)<2e-3&&fabs(s.links[4].Q/q4-1)<2e-3,"outlets: %.4f %.4f %.4f %.4f %.4f m3/s (%.4f %.4f 0 %.4f %.4f)",s.links[0].Q,s.links[1].Q,s.links[2].Q,s.links[3].Q,s.links[4].Q,q0,q1,-q3,q4);
    CHECK(fabs(sum-0.01)<1e-12&&fabs(te-3960)<=4&&s.nodes[3].eta<3.001,"a basin of 40 m3 with a throttle of 10 l/s is empty after %.0f s (3960 s to 2 cm)",te); }

  // 9e. rules with times and priorities, a gate that opens slowly, the restart, dry weather flow over a week and a year
  { auto net=[&](HS &s){ s.nodes={basin("a",0,1e7),basin("b",-5,1e7)}; s.nodes[0].h0=2; HS::link o; o.id="o"; o.type=HS::ORIFICE; o.a=0; o.b=1; o.cd=0.6; o.sec.type=SEC::RECT_CLOSED; o.sec.H=0.4; o.sec.B=1; o.rate=100; o.setting=0; s.links={o};
      HS::condition t; t.what=HS::TIME; t.rel=HS::GE; t.v=50; HS::condition u; u.what=HS::TIME_OPEN; u.k=0; u.rel=HS::GT; u.v=300; s.rules={{"open",1,{t},{{0,1}},{}},{"shut",2,{u},{{0,0}},{}}}; start(s); };
    HS s; net(s); double tf=0,tc=0; double qh=0; vector<double> st; HS r; net(r); bool same=true,ok=true; for(int k=0;k<2000;++k){ s.step(1.0); double S=s.links[0].setting; if(!tf&&S>=1) tf=s.t; if(s.t==100) qh=s.links[0].Q; if(!tc&&tf&&S<=0) tc=s.t; if(k==120){ s.get_state(st); ok=r.set_state(st); } if(k>120){ r.step(1.0); same=same&&r.links[0].Q==s.links[0].Q; } }
    const double qe=0.6*0.2*sqrt(2*9.81*1.9);
    CHECK(fabs(tf-150)<=1&&fabs(qh/qe-1)<0.03&&tc>=450&&tc<=453&&ok&&same,"rules: the gate is open at %.0f s (150), half open it passes %.3f m3/s (%.3f), shut at %.0f s (451), a restart is bitwise",tf,qh,qe,tc);
    HS d; d.nodes={basin("a",0,1e7)}; d.nodes.push_back(basin("b",0,1)); d.links={pipe("p",0,1,10,0,0,0.5,0.013)}; vector<double> hr(24),we(24); for(int k=0;k<24;++k){ hr[k]=0.5+k/23.0; we[k]=2; } d.patterns={{"m",0,{1,1,1,1,1,3,1,1,1,1,1,1}},{"d",1,{1,1,1,1,1,2,1}},{"h",2,hr},{"w",3,we}};
    HS::dryflow f; f.q=0.001; f.pat={0,1,2,3}; d.nodes[0].dry={f}; d.day0=15520; d.clock0=6*3600; d.dtmax=600; start(d);     // Friday 2012-06-29 06:00
    double v[4]; double Vo=0; const double te[4]={18*3600.0,42*3600.0,66*3600.0,90*3600.0}; for(int k=0;k<4;++k){ while(d.t<te[k]-1) d.step(600.0); v[k]=d.Vin-Vo; Vo=d.Vin; }
    double fr=0; for(int k=6;k<24;++k) fr+=hr[k]; const double ex[4]={0.001*3600*fr*3*2,0.001*86400*2*3,0.001*86400*2*1,0.001*86400*1};   // Friday, Saturday in June, Sunday and Monday in July
    double e=0; for(int k=0;k<4;++k) e=fmax(e,fabs(v[k]/ex[k]-1)); CHECK(e<1e-9,"dry weather flow with patterns of month, day, hour and weekend: %.1f %.1f %.1f %.1f m3 (error %.1e)",v[0],v[1],v[2],v[3],e); }

  // 9f. a gully that takes leaves: constant weir head, c m2 of leaves in every m3, the share keep stays: caught a = A ln(1 + keep c Q0 t/A)
  { auto net=[&](HS &s){ s.nodes={basin("a",0,1e7),basin("b",-5,1e7)}; s.nodes[0].h0=0.02; HS::link o; o.id="g"; o.type=HS::OPENING; o.a=0; o.b=1; o.width=1.2; o.area=0.09; o.cw=0.54; o.cd=0.6; o.plate=0.18; o.keep=0.7; s.links={o}; start(s); };
    HS s,r; net(s); net(r); const double c=0.2; double q0=0; vector<double> st; bool ok=false,same=true; double sum=0;
    for(int k=0;k<1800;++k){ s.step(1.0); if(k==0) q0=s.links[0].Q; sum+=s.links[0].vol; s.catch_leaves(0,c*s.links[0].vol); if(k==600){ s.get_state(st); ok=r.set_state(st); } if(k>600){ r.step(1.0); r.catch_leaves(0,c*r.links[0].vol); same=same&&r.links[0].Q==s.links[0].Q&&r.links[0].caught==s.links[0].caught; } }
    const double a=0.18*log(1+0.7*c*q0*1800/0.18);
    CHECK(fabs(s.links[0].caught/a-1)<2e-3&&fabs(s.links[0].Q/(q0*exp(-a/0.18))-1)<5e-3&&fabs(s.links[0].caught+s.links[0].passed-c*sum)<1e-12&&ok&&same,"leaves on a grate: %.4f m2 after 30 min (%.4f), %.2f of the discharge left, a restart is bitwise",s.links[0].caught,a,s.links[0].Q/q0); }

  // 9g. a sewer with dry side pipes under pulses of inflow, long steps: it rises over the mouth of a side pipe and falls again
  // within a step; a point without water gives none, the iteration ends (own random numbers: the same with every compiler)
  { int stopped=0,nets=0; double err=0;
    for(int s : {9,17,98,177,254,315}){ unsigned long long g=1000003ull*(s+1); auto U=[&]{ g=g*6364136223846793005ull+1442695040888963407ull; return (g>>33)/2147483648.0; };
      HS h; string e; vector<string> nt; const char *f="hydro_sewer_9g.tmp"; { FILE *o=fopen(f,"w"); string p,x,q; char b[400]; double z=5; fprintf(o,"[OPTIONS]\nFLOW_UNITS CMS\n[JUNCTIONS]\n");
        for(int k=0;k<6;++k){ const double zs=z+0.05+0.6*U(), L=15+50*U(), D=0.2+0.3*U(), Ls=8+40*U(), o2=0.05*U(), Ds=0.15+0.15*U(); fprintf(o,"M%d %.6f 3 0 0 0\nS%d %.6f 3 0 0 0\n",k,z,k,zs);
          snprintf(b,400,"C%d M%d %s%.0d %.6f 0.013 0 0\nL%d S%d M%d %.6f 0.013 0 %.6f\n",k,k,k<5?"M":"O",k<5?k+1:0,L,k,k,k,Ls,o2); p+=b; snprintf(b,400,"C%d CIRCULAR %.6f 0 0 0\nL%d CIRCULAR %.6f 0 0 0\n",k,D,k,Ds); x+=b; z-=0.2*U()*L/30; }
        fprintf(o,"[OUTFALLS]\nO %.6f FREE NO\n[CONDUITS]\n%s[XSECTIONS]\n%s",z,p.c_str(),x.c_str()); fclose(o); }
      const bool in=h.read_inp(f,e,nt)&&h.ini(e); remove(f); ++nets; if(!in){ ++stopped; continue; }
      const double dt=0.5+3*U(); for(int k=0;k<1500&&h.converged;++k){ for(int m=0;m<6;++m){ const double a=U(), w=U(); h.nodes[h.find_node("M"+to_string(m))].q=a<0.08?0.25*w:0; } h.step(dt); }
      stopped+=!h.converged; err=max(err,fabs(h.error())); }
    CHECK(stopped==0&&err<1e-10,"dry side pipes under pulses: %d of %d sewers stopped, volume error %.1e m3",stopped,nets,err); }

  // 9h. what a pipe can carry, how long it was full at both ends, the water that came up through an opening, their restart
  { HS s; s.nodes={nodeof("a",2),nodeof("b",1),nodeof("c",0),outfall("o",-1,HS::FREE),nodeof("m",-1)}; HS::node u; u.id="s"; u.type=HS::SURFACE; s.nodes.push_back(u); s.nodes[0].ground=s.nodes[1].ground=50;
    HS::link o; o.id="m"; o.type=HS::OPENING; o.a=5; o.b=4; o.width=1.885; o.area=0.283; o.cw=0.54; o.cd=0.6; s.links={pipe("p",0,1,100,2,1,0.4,0.013),pipe("q",1,2,100,1,0,0.4,0.013),pipe("r",2,3,100,0,-1,0.4,0.013),o};
    HS r=s; start(s); start(r); s.set_surface(5,50,0,0); r.set_surface(5,50,0,0); const double Qf=0.3117/0.013*pow(0.4,8.0/3.0)*0.1; double V=0; vector<double> st; bool ok=false;
    for(int k=0;k<1800;++k){ const double q=(k>=600&&k<1200?1.4:0.8)*Qf; s.nodes[0].q=q; s.nodes[4].q=0.01; V=s.surface_volume(5); s.set_surface(5,50,0,V); s.step(1.0); if(k==900){ s.get_state(st); ok=r.set_state(st); } if(k>900){ r.nodes[0].q=q; r.nodes[4].q=0.01; r.set_surface(5,50,0,r.surface_volume(5)); r.step(1.0); } }
    CHECK(fabs(s.full_discharge(0)/Qf-1)<1e-3&&fabs(s.links[0].tfull-600)<30&&s.links[2].tfull==0&&fabs(s.links[3].back/s.surface_volume(5)-1)<1e-9&&ok&&r.links[0].tfull==s.links[0].tfull&&r.links[3].back==s.links[3].back,
      "a pipe of %.4f m3/s (%.4f) is full for %.0f s of 600 s with 1.4 times that, %.2f m3 came up, a restart keeps both",s.full_discharge(0),Qf,s.links[0].tfull,s.links[3].back); }

  // 9i. water that falls out of an outfall of given level into a manhole, the pipe drawn in one direction and in the other
  { double Q[2]={0,0}, er=0; bool ok=true; for(int k=0;k<2;++k){ HS s; s.dx=50; s.nodes={outfall("o",1,HS::FIXED,1.3),nodeof("a",-1),outfall("f",-1.5,HS::FREE)}; s.links={k?pipe("p",1,0,20,0.9,1,0.4,0.013):pipe("p",0,1,20,1,0.9,0.4,0.013),pipe("q",1,2,50,-1,-1.5,0.6,0.013)};
      start(s); for(int m=0;m<1200;++m) s.step(0.5); Q[k]=(k?-1:1)*s.links[0].Q; ok=ok&&s.converged&&fabs(s.links[1].Q/Q[k]-1)<1e-6; er=max(er,fabs(s.error())); }
    CHECK(ok&&Q[0]>0.05&&fabs(Q[1]/Q[0]-1)<1e-9&&er<1e-10,"a fall from an outfall into a manhole: %.4f m3/s, drawn the other way %.4f, volume error %.1e m3",Q[0],Q[1],er); }

  // 9j. a sewer with 400 side pipes under pulses that fill it, steps of 3 s: points that go round the same few states are damped,
  // the nested iteration is not needed for them; a manhole without coordinates is known as such
  { double most=0, err=0; bool ok=true, placed=false; for(int s : {5,6}){ unsigned long long g=1000003ull*(s+1); auto U=[&]{ g=g*6364136223846793005ull+1442695040888963407ull; return (g>>33)/2147483648.0; };
      HS h; string e; vector<string> nt; const int N=400; const char *f="hydro_sewer_9j.tmp"; { FILE *o=fopen(f,"w"); string p,x; char b[900]; double z=60; fprintf(o,"[OPTIONS]\nFLOW_UNITS CMS\n[JUNCTIONS]\n");
        for(int k=0;k<N;++k){ const double zs=z+0.05+0.6*U(), L=15+50*U(), D=0.2+0.3*U()+0.0015*k, Ls=8+40*U(), o2=0.05*U(), Ds=0.15+0.15*U(); fprintf(o,"M%d %.6f 3 0 0 0\nS%d %.6f 3 0 0 0\n",k,z,k,zs);
          snprintf(b,900,"C%d M%d %s%.0d %.6f 0.013 0 0\nL%d S%d M%d %.6f 0.013 0 %.6f\n",k,k,k<N-1?"M":"O",k<N-1?k+1:0,L,k,k,k,Ls,o2); p+=b; snprintf(b,900,"C%d CIRCULAR %.6f 0 0 0\nL%d CIRCULAR %.6f 0 0 0\n",k,D,k,Ds); x+=b; z-=0.2*U()*L/30; }
        fprintf(o,"[OUTFALLS]\nO %.6f FREE NO\n[CONDUITS]\n%s[XSECTIONS]\n%s[COORDINATES]\nM0 5 6\n",z,p.c_str(),x.c_str()); fclose(o); }
      ok=h.read_inp(f,e,nt)&&h.ini(e)&&ok; remove(f); if(!ok) break; placed=h.nodes[h.find_node("M0")].placed&&!h.nodes[h.find_node("M1")].placed;
      const double dt=0.5+3*U(); int st=0; for(int k=0;k<300&&h.converged;++k,++st){ for(int m=0;m<N;++m){ const double a=U(), w=U(); h.nodes[h.find_node("M"+to_string(m))].q=a<0.05?0.3*w:0; } h.step(dt); }
      ok=ok&&h.converged; most=max(most,h.solves/(double)st); err=max(err,fabs(h.error())); }
    CHECK(ok&&placed&&most<9.5&&err<1e-6,"400 side pipes under pulses that fill the sewer, 3 s steps: %.1f solves a step (12.0 without damping), volume error %.1e m3",most,err); }

  // 10. the network hydro_sewer_test.inp against SWMM
  //     (velocity_head off: SWMM takes the velocity head at the entrance of a pipe only through its loss coefficients)
  { HS s; s.velocity_head=false; string e; vector<string> notes; ifstream ref("hydro_sewer_test_swmm.txt");
    if(!s.read_inp("hydro_sewer_test.inp",e,notes) || !s.ini(e) || !ref) CHECK(false,"network file or SWMM reference: %s",e.c_str());
    else { string line; vector<string> col; double emax=0; vector<double> se,sr,mx,mm; vector<double> v;
      while(getline(ref,line)){ if(line.empty()||line[0]=='#') continue; stringstream ss(line); string w;
        if(col.empty()){ ss>>w; while(ss>>w) col.push_back(w); se.assign(col.size(),0); sr=mx=mm=se; continue; }
        double t; ss>>t; v.assign(col.size(),0); for(auto &q:v) ss>>q;
        while(s.t<t-1e-6) s.step(1.0);
        for(size_t k=0;k<col.size();++k){ int n=s.find_node(col[k]), l=s.find_link(col[k]); double m = n>=0 ? s.nodes[n].eta-s.nodes[n].z : s.links[l].Q;
          se[k]+=(m-v[k])*(m-v[k]); sr[k]+=1; mx[k]=fmax(mx[k],fabs(v[k])); mm[k]=fmax(mm[k],fabs(m)); } }
      double dn=0,ds=0,dl=0,rl=0; int kn=0,kl=0; double qref=0;
      for(size_t k=0;k<col.size();++k) if(s.find_node(col[k])<0) qref=fmax(qref,mx[k]);
      for(size_t k=0;k<col.size();++k){ bool nd=s.find_node(col[k])>=0; double rms=sqrt(se[k]/sr[k]);
        printf("      %-4s peak %8.4f  SWMM %8.4f %s  rms difference %.4f\n",col[k].c_str(),mm[k],mx[k],nd?"m   ":"m3/s",rms);
        if(nd){ emax=fmax(emax,rms); if(col[k]=="S1") ds=fabs(mm[k]-mx[k]); else { dn=fmax(dn,fabs(mm[k]-mx[k])); ++kn; } } else { rl=fmax(rl,rms/qref); dl=fmax(dl,fabs(mm[k]-mx[k])/qref); ++kl; } }
      CHECK(kn>0&&kl>0&&dn<0.02&&ds<0.13&&emax<0.09&&dl<0.025&&rl<0.03,"against SWMM: peak depths of %d manholes within %.3f m, of the basin %.3f m (rms at most %.3f m), peak discharges of %d links within %.1f %% of the largest (rms %.1f %%)",kn,dn,ds,emax,kl,100*dl,100*rl);
      CHECK(fabs(s.error())<1e-7 && s.converged,"network: volume error %.1e m3 of %.0f m3",s.error(),s.Vin); } }

  // 10b. hydro_sewer_control.inp against SWMM (slot method): egg-shaped pipes, pumps with levels and rules, a throttled basin, a gate
  { HS s; s.velocity_head=false; string e; vector<string> notes; ifstream ref("hydro_sewer_control_swmm.txt");
    if(!s.read_inp("hydro_sewer_control.inp",e,notes) || !s.ini(e) || !ref) CHECK(false,"network file or SWMM reference: %s",e.c_str());
    else { string line; vector<string> col; vector<double> v,mx,mm; vector<vector<double>> A,B; while(getline(ref,line)){ if(line.empty()||line[0]=='#') continue; stringstream ss(line); string w;
        if(col.empty()){ ss>>w; while(ss>>w) col.push_back(w); mx.assign(col.size(),0); mm=mx; continue; }
        double t; ss>>t; v.assign(col.size(),0); for(auto &q:v) ss>>q; A.push_back(v); while(s.t<t-1e-6) s.step(1.0);
        for(size_t k=0;k<col.size();++k){ int n=s.find_node(col[k]); v[k]=n>=0?s.nodes[n].eta-s.nodes[n].z:s.links[s.find_link(col[k])].Q; } B.push_back(v); }
      double dn=0,dq=0,vol=0; int late=0,sw=0; for(size_t k=0;k<col.size();++k){ const int l=s.find_link(col[k]); double a=0,b=0,qa=0,qb=0,r=0; for(size_t j=0;j<A.size();++j){ a=fmax(a,fabs(A[j][k])); b=fmax(b,fabs(B[j][k])); qa+=A[j][k]*120; qb+=B[j][k]*120; r+=pow(A[j][k]-B[j][k],2);
            if(l>=0&&s.links[l].type==HS::PUMP&&j>0){ bool x=(A[j][k]>1e-6)!=(A[j-1][k]>1e-6), y=(B[j][k]>1e-6)!=(B[j-1][k]>1e-6); sw+=x; late+=x!=y; } }
          if(l<0) dn=fmax(dn,sqrt(r/A.size())); else { dq=fmax(dq,fabs(a-b)); vol=fmax(vol,fabs(qa-qb)/3209); } }
      CHECK(notes.empty()&&dn<0.04&&dq<0.01&&vol<0.01&&sw>30&&late==0,"control network against SWMM: depths within %.3f m rms, peak discharges within %.4f m3/s, volumes within %.1f %% of the inflow, %d switchings of the pumps in the same 2 min (%d not)",dn,dq,100*vol,sw,late);
      CHECK(fabs(s.error())<1e-7&&s.converged,"control network: volume error %.1e m3 of %.0f m3",s.error(),s.Vin); } }

  // 11. a city: 10000 pipes of 40 m, a tree with loops, a storm that puts part of it under pressure
  { HS s; mt19937 g(3); const int N=10000; uniform_real_distribution<double> U(0,1); vector<double> up(N+1,0.0); vector<int> par(N+1,0);
    s.nodes.push_back(outfall("o",0,HS::FREE)); vector<double> z(N+1,0.0);
    for(int k=1;k<=N;++k){ par[k]=k<4?0:(int)(k/2.0-1.5*U(g)*sqrt((double)k)); if(par[k]<1) par[k]=k==1?0:1; z[k]=z[par[k]]+0.12+0.2*U(g); HS::node n=nodeof("n",z[k]); n.ground=z[k]+2.5; s.nodes.push_back(n); }
    for(int k=N;k>=1;--k){ up[k]+=1; up[par[k]]+=up[k]; }
    for(int k=1;k<=N;++k) s.links.push_back(pipe("p",k,par[k],40,z[k],z[par[k]],fmax(0.25,0.21*pow(up[k],0.375)),0.013));
    s.dx=20; start(s); auto t0=chrono::steady_clock::now(); int st=0; for(;s.t<600;++st){ double f=s.t<300?s.t/300:fmax(0.0,2-s.t/300); for(int k=1;k<=N;++k) s.nodes[k].q=0.02*f; s.step(1.0); }
    double ms=chrono::duration<double>(chrono::steady_clock::now()-t0).count()*1000/st;
    int full=0; for(int k=1;k<=N;++k) if(s.nodes[k].etamax>z[k]+s.links[k-1].sec.H) ++full;
    CHECK(fabs(s.error())<1e-5 && s.converged && full>0,"city with %d pipes, %d heads: %.0f ms per step (%.1f solves), %.0f m3 in, %.0f m3 spilled, %d manholes above the crown, volume error %.1e m3",N,s.unknowns(),ms,(double)s.solves/st,s.Vin,s.Vspill,full,s.error()); }

  printf(fails?"\n%d FAILED\n":"\nall passed\n",fails); return fails;
}
