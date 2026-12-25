// Standalone check of the sewer network of REEF3D::HYDRO (src/hydro_sewer*.{h,cpp}): no MPI, no REEF3D solver.
// Build:  g++ -O2 -std=c++20 -I../../src hydro_sewer_test.cpp ../../src/hydro_sewer*.cpp -o hydro_sewer_test
// Run:    ./hydro_sewer_test                       (in Regression/unit: reads hydro_sewer_test.inp, hydro_sewer_test_swmm.txt)
//         ./hydro_sewer_test run net.inp tend dt every > out.txt     heads and discharges of a network in the format of the reference
// Checks: 1 sections (width = dA/dh, split, critical depth), 2 the direct solver, 3 uniform flow against Manning,
// 4 free oscillation between two basins, 5 a pressurised surge in a blocked pipe against the exact shock, 6 water at
// rest, 7 critical outflow and an
// overloaded steep pipe, 8 filling, spilling and draining of a dry network, 9 weir, orifice, flap gate and openings to the
// surface,
// 10 a network against EPA SWMM 5.2 (reference file: hydro_sewer_swmm.py), 11 a city with 10000 pipes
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
