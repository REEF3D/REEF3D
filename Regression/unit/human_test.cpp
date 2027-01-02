// Standalone check of the people in the flood (Z 50: src/human_body.cpp, human_motor.cpp, human_run.cpp,
// human_gait.cpp, human_map.cpp, human_brain.cpp, human_skin.cpp): no MPI, no REEF3D solver, the water is given.
// Build:  g++ -O2 -std=c++20 -I../../src -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY human_test.cpp \
//         ../../src/human_body.cpp ../../src/human_motor.cpp ../../src/human_run.cpp \
//         ../../src/human_map.cpp ../../src/human_brain.cpp ../../src/human_skin.cpp \
//         ../../src/human_gait.cpp -o human_test
// (the cars: car_test.cpp)
// Run:    ./human_test
// Checks: body mass, volume and height; free flight keeps the momentum and the angular momentum; afloat without muscles the
// body hangs upright with ~98 % of its volume in the water; standing; walking at the wanted speed; wading; a push while
// standing and while walking; a child; getting up from the front and from the back; swimming with the head up from an
// upright start; the critical velocity of standing against the flume tests of Karvonen et al. (2000) and Jonkman &
// Penning-Rowsell (2008); the state from a checkpoint continues bitwise; walls and steps of the map; the way of the brain
// around a wall, out of the way of the water, between cars and out of their way, a car that pushes; the walk of a man, a woman and a child against the joint angles, the cadence
// and the stance time measured by Schwartz et al. (2008); turning and stopping on the way; bracing with one foot ahead; turning about; running
// against measured runners, on slopes, round a corner, in shallow water, and stopping; a kerb up and down; groups that run from a flood; running from a bore; the
// volunteer of Van der Meer et al. (2022) in overtopping waves; the skins: closed, with the volume of the body.
// Architect: Hans Bihs

#include"human_body.h"
#include"human_motor.h"
#include"human_map.h"
#include"human_brain.h"
#include"human_skin.h"
#include"human_gait.h"

#include<cstdio>
#include<string>
#include<map>
#include<vector>
#include<random>
#include<memory>
#include<array>

typedef human_body::vec vec;
typedef human_motor::vec2 vec2;

static const double pi = 3.14159265358979;
static int nfail = 0, npass = 0;
static void check(bool ok, const std::string &what)
{
    std::printf("%s  %s\n",ok ? "ok    " : "FAILED",what.c_str());
    if(ok) ++npass; else ++nfail;
}
static std::string num(double v, const char *f = "%.3f") {char b[64]; std::snprintf(b,64,f,v); return b;}

struct sim
{
    human_body b; human_motor m;
    double h = 1.0e-3;
    sim(double H, double M, bool f, double head = 0.0, const human_map *g = nullptr, double cd = 1.1)
    {
        b.setup(H,M,f,0.98,1000.0,9.81,cd,0.012);
        b.place(0.0,0.0,0.0,head);
        m.setup(&b,[g](double x, double y) {return g ? g->ground(x,y) : 0.0;});
        m.place(head);
        for(auto &c : b.cp) c.g.p = vec::Zero();
    }
    void water(double d, vec u, bool shear = false)
    {
        for(auto &e : b.elem)
        {
            e.w.wet = d>0.0; e.w.zs = d; e.w.zb = 0.0;
            e.w.u = shear ? vec(u*(8.0/7.0)*std::pow(std::min(1.0,std::max(0.0,e.xw(2))/d),1.0/7.0)) : u;
        }
    }
    void step() {m.control(h); b.step(h);}
};

static double critical(double H, double M, double d)
{
    sim s(H,M,false,3.14159265,nullptr,1.5);        // (clothed)
    double U = 0.0;
    const double x0 = s.b.com(0);
    for(int n=0; n<90000; ++n)
    {
        U = std::max(0.0,n*s.h-1.0)*0.1;
        s.water(d,vec(U,0.0,0.0),true);
        s.step();
        if(s.m.falls()>0 || s.b.com(0)-x0>1.0) break;
    }
    return U;
}

// the walk against the one measured on people (Schwartz et al. 2008, human_gait): joint angles over the cycle, cadence, stance, peak of the
// load, the body up and down
static void t_measured()
{
    const struct {double H, M; bool f; double v; const char *n;} P[3] = {{1.75,75.0,false,1.3,"man"},{1.66,62.0,true,1.2,"woman"},{1.30,28.0,false,1.0,"child"}};
    for(const auto &w : P)
    {
        sim s(w.H,w.M,w.f,0.0,nullptr,1.5);
        std::vector<std::array<double,9>> r;
        const double W = s.b.M*s.b.g;
        for(int n=0; n<11000; ++n)
        {
            s.m.vwant = vec2(n<300 ? 0.0 : w.v,0.0);
            s.step();
            if(n>4000) r.push_back({s.b.com(0),s.b.com(2),s.b.q(human_body::HIP_R_P),s.b.q(human_body::KNEE_R),s.b.q(human_body::ANK_R_P),s.b.q(human_body::HIP_L_P),s.b.q(human_body::KNEE_L),s.b.q(human_body::ANK_L_P),s.b.footload[0]/W});
        }
        human_gait G; G.set(&s.b,w.v);
        std::vector<int> hs; int off = 0;
        for(int n=0; n<int(r.size()); ++n) {if(r[n][8]<0.02) ++off; else {if(off>150) hs.push_back(n); off = 0;}}
        double e[3] = {9.0,9.0,9.0}, cad = 0.0, st = 0.0, pk = 0.0, z0 = 9.0, z1 = -9.0;
        const double v = (r.back()[0]-r[0][0])/(1.0e-3*(r.size()-1));
        if(hs.size()>3)
        {
            const int N = int(hs.size())-1;
            cad = 2.0*N/(1.0e-3*(hs[N]-hs[0]));
            e[0] = e[1] = e[2] = 0.0;
            for(int g=0; g<N; ++g) for(int k=0; k<25; ++k)
            {
                const double p = k/25.0; const auto &q = r[hs[g]+(hs[g+1]-hs[g])*k/25];
                e[0] += std::pow(q[2]-G.hip(p),2); e[1] += std::pow(q[3]-G.knee(p),2); e[2] += std::pow(q[4]-G.ankle(p),2);
            }
            for(double &x : e) x = 57.3*std::sqrt(x/(25.0*N));
            for(int n=hs[0]; n<hs[N]; ++n) {st += r[n][8]>0.02; pk = std::max(pk,r[n][8]); z0 = std::min(z0,r[n][1]); z1 = std::max(z1,r[n][1]);}
            st /= hs[N]-hs[0];
        }
        check(s.m.falls()==0 && e[0]<8.0 && e[1]<9.0 && e[2]<8.0 && std::fabs(cad*G.T-1.0)<0.12 && std::fabs(st-G.off)<0.05 && pk<1.7 && z1-z0<0.07*s.b.leg,
              std::string("the walk of a ")+w.n+" at "+num(v,"%.2f")+" m/s against the measured one: hip, knee, ankle within "+num(e[0],"%.1f")+", "+num(e[1],"%.1f")+", "+num(e[2],"%.1f")+
              " deg (rms), "+num(cad,"%.2f")+" steps/s ("+num(1.0/G.T,"%.2f")+"), stance "+num(st,"%.2f")+" ("+num(G.off,"%.2f")+"), load up to "+num(pk,"%.2f")+" weights, "+num(100.0*(z1-z0),"%.1f")+" cm up and down");
    }
}

// running: from standing to a run and to standing again, against runners measured by motion capture (CMU, subjects 9, 16 and 35: 2.6 to
// 3 steps a second, the knee of the free leg up to 85 to 115 deg, the shoulders calm); up and down slopes, round a corner, in shallow
// water; a restart in the middle of it
static void t_running()
{
    struct what {double H, M; bool f; double v, sl, turn, d; const char *n;};
    const what P[11] = {{1.80,80.0,false,2.4,0.0,0.0,0.0,"man"},{1.80,80.0,false,3.0,0.0,0.0,0.0,"man"},{1.80,80.0,false,3.7,0.0,0.0,0.0,"man"},
        {1.66,62.0,true,2.3,0.0,0.0,0.0,"woman"},{1.66,62.0,true,3.3,0.0,0.0,0.0,"woman"},{1.30,28.0,false,2.6,0.0,0.0,0.0,"child"},
        {1.80,80.0,false,3.0,0.12,0.0,0.0,"man up 0.12"},{1.80,80.0,false,3.0,-0.12,0.0,0.0,"man down 0.12"},{1.66,62.0,true,2.8,0.0,1.2,0.0,"woman round a corner"},
        {1.80,80.0,false,3.0,0.0,0.0,0.10,"man in 0.10 m of water"},{1.66,62.0,true,2.8,0.0,0.0,0.10,"woman in 0.10 m of water"}};
    int stumbled = 0;
    for(int k=0; k<11; ++k)
    {
        const what &w = P[k];
        human_map g; g.size(320,200); g.dx = g.dy = 0.25;
        for(int j=0; j<200; ++j) for(int i=0; i<320; ++i) g.zg[g.id(i,j)] = 20.0+w.sl*(i+0.5)*0.25;
        sim s(w.H,w.M,w.f,0.0,&g);
        s.b.pos += vec(6.0,25.0,g.ground(6.0,25.0)); s.b.kinematics(); s.m.place(0.0);
        double way = 0.0, air = 0.0, knee = 0.0, y0 = 9.0, y1 = -9.0; int n0 = 0, n1 = 0, nf = 0;
        const double t0 = 5.0, t1 = 10.0;
        for(int n=0; n<14000; ++n)
        {
            const double t = n*s.h, a = t<4.5 ? 0.0 : w.turn, v = t<0.3 || t>t1 ? 0.0 : w.v;
            s.m.vwant = vec2(v*std::cos(a),v*std::sin(a)); s.m.hwant = a;
            for(auto &c : s.b.cp) g.contact(c.xw,c.g);
            for(auto &e : s.b.elem) {e.w.wet = w.d>0.0; e.w.zb = g.ground(e.xw(0),e.xw(1)); e.w.zs = e.w.zb+w.d; e.w.u = vec::Zero();}
            s.step();
            if(t>t0 && t<t1)
            {
                nf = s.m.falls();
                if(n0==0) n0 = s.m.steps();
                n1 = s.m.steps();
                way += (s.b.vcom(0)*std::cos(a)+s.b.vcom(1)*std::sin(a))*s.h;
                knee = std::max(knee,57.3*s.b.q(human_body::KNEE_R));
                const human_body::mat &R = s.b.seg[human_body::THORAX].R;
                const double yaw = 57.3*std::remainder(std::atan2(R(1,0),R(0,0))-s.m.head(),2.0*pi);
                if(w.turn==0.0) {y0 = std::min(y0,yaw); y1 = std::max(y1,yaw);}
                if(s.b.footload[0]+s.b.footload[1]<0.02*s.b.M*s.b.g) air += s.h/(t1-t0);
            }
        }
        const double v = way/(t1-t0), cad = (n1-n0)/(t1-t0);
        stumbled += s.m.falls()>0;
        const bool flat = k<6;
        check(nf==0 && stumbled<=1 && (flat ? std::fabs(v/w.v-1.0)<0.12 : v>0.5*w.v) && (!flat || (air>0.05 && knee>70.0 && knee<130.0 && y1-y0<40.0 && cad>2.2 && cad*std::sqrt(s.b.leg/0.95)<3.6)) && (s.m.falls()>0 || s.m.mode()==human_motor::STAND),
              std::string("running: ")+w.n+" at "+num(v,"%.2f")+" m/s (wanted "+num(w.v,"%.1f")+"), "+num(cad,"%.1f")+" steps/s, "+num(100.0*air,"%.0f")+" % of the time in the air, knee up to "+num(knee,"%.0f")+
              " deg"+(w.turn==0.0 ? ", shoulders "+num(y1-y0,"%.0f")+" deg" : "")+", and stops, "+std::to_string(s.m.falls())+" falls");
    }
    // a restart in the middle of a run
    sim a(1.75,75.0,false);
    auto go = [](sim &s, int n0, int n1) {for(int n=n0; n<n1; ++n) {s.water(0.05,vec(0.0,0.5,0.0)); s.m.vwant = vec2(3.0,0.0); s.step();}};
    go(a,0,4321);
    const bool ran = a.m.mode()==human_motor::RUN;
    std::vector<double> v; a.b.pack(v); a.m.pack(v);
    sim c(1.75,75.0,false);
    const double *p = v.data(); c.b.unpack(p); c.m.unpack(p);
    go(a,4321,7000); go(c,4321,7000);
    check(ran && p==v.data()+v.size() && (a.b.pos-c.b.pos).norm()==0.0 && (a.b.q-c.b.q).norm()==0.0,"restart of a run: difference " + num((a.b.pos-c.b.pos).norm() + (a.b.q-c.b.q).norm(),"%.1e"));
}

// a kerb on the way: up, and (harder) down
static void t_kerb()
{
    for(int down=0; down<2; ++down)
    {
        int fell = 0, stuck = 0;
        for(int k=0; k<24; ++k)
        {
            const double H[3] = {1.80,1.66,1.30}, M[3] = {80.0,62.0,28.0}, dx = k%2 ? 0.10 : 0.25, z = k%4<2 ? 0.10 : 0.15, xe = 4.5+0.07*k;
            human_map g; g.size(int(14.0/dx),int(4.0/dx)); g.dx = g.dy = dx;
            for(int j=0; j<g.ny; ++j) for(int i=0; i<g.nx; ++i) g.zg[g.id(i,j)] = 20.0+(((i+0.5)*dx>xe)==(down==0) ? z : 0.0);
            sim s(H[k%3],M[k%3],k%3==1,0.0,&g);
            s.b.pos += vec(2.0,2.0,g.ground(2.0,2.0)); s.b.kinematics(); s.m.place(0.0);
            const double v = 0.7+0.1*(k%6);
            for(int n=0; n<13000 && s.m.falls()==0 && s.b.com(0)<xe+3.0; ++n)
            {
                s.m.vwant = vec2(n<300 ? 0.0 : v,0.0); s.m.hwant = 0.0;
                for(auto &c : s.b.cp) g.contact(c.xw,c.g);
                s.step();
            }
            fell += s.m.falls()>0; stuck += s.m.falls()==0 && s.b.com(0)<xe+1.0;
        }
        check(fell<=(down==0 ? 5 : 9) && stuck==0,std::string(down==0 ? "up" : "down")+" a kerb of 0.10 and 0.15 m: "+std::to_string(fell)+" of 24 fall, "+std::to_string(stuck)+" stay in front of it");
    }
}

// groups on a beach between two walls: a flood comes from behind, they turn, start, run, keep off each other and off the walls, and
// slow down at the refuge
static void t_group()
{
    int fell = 0, there = 0, all = 0;
    for(int q=0; q<3; ++q)
    {
        std::mt19937 G(77+q);
        auto U = [&](double a, double b) {return a+(b-a)*(double(G())/4294967296.0);};
        const double dx = 0.3;
        human_map g; g.size(200,40); g.dx = g.dy = dx; g.open[0] = g.open[1] = true;
        for(int j=0; j<g.ny; ++j) for(int i=0; i<g.nx; ++i) g.zg[g.id(i,j)] = 20.0+(i+0.5)*dx/15.0;
        const int N = 8;
        std::vector<std::unique_ptr<sim>> S; std::vector<std::unique_ptr<human_brain>> B;
        for(int n=0; n<N; ++n)
        {
            const bool child = n%4==3, woman = n%4==1; const double H = child ? U(1.25,1.5) : woman ? U(1.58,1.75) : U(1.72,1.9);
            S.emplace_back(new sim(H,(child ? 16.5 : 24.0)*H*H,woman,U(-3.1,3.1),&g,1.5));
            const double x = 2.0+2.2*(n/2)+U(-0.4,0.4), y = (n%2 ? 3.2 : 8.8)+U(-2.4,2.4);
            S[n]->b.pos += vec(x,y,g.ground(x,y)); S[n]->b.kinematics(); S[n]->m.place(S[n]->b.heading());
            B.emplace_back(new human_brain); human_brain &b = *B[n];
            b.refuges = {{52.0,6.0,2.0}}; b.warned = 1.0; b.react = U(0.5,1.5); b.speed = 1.4*std::sqrt(std::min(1.0,H/1.66));
            b.srun = child ? 2.7 : woman ? 3.0 : 3.3; b.hvmax = 0.0045*H*S[n]->b.M; b.setup(&S[n]->b,&S[n]->m,&g);
        }
        std::vector<char> down(N,0), arr(N,0);
        for(int k=0; k<30000; ++k)
        {
            const double t = k*1.0e-3;
            if(k%50==0) for(size_t c=0; c<g.zg.size(); ++c)
            {
                const bool w = t>1.0 && (double(c%size_t(g.nx))+0.5)*dx<std::max(0.8,1.6*t-11.0);
                g.wet[c] = w; g.zs[c] = g.zg[c]+(w ? 0.3 : 0.0); g.u[c] = w ? 3.0 : 0.0;
            }
            for(int n=0; n<N; ++n)
            {
                if(down[n]) continue;
                B[n]->others.clear();
                for(int m=0; m<N; ++m) if(m!=n) B[n]->others.push_back(S[m]->b.com.head<2>());
                for(auto &c : S[n]->b.cp) g.contact(c.xw,c.g);
                B[n]->decide(t,1.0e-3,S[n]->m); S[n]->step();
                if(B[n]->act()==human_brain::ARRIVED) arr[n] = 1;
                if(S[n]->m.falls()>0) down[n] = 1;
            }
        }
        for(int n=0; n<N; ++n) {fell += down[n]; there += arr[n]; ++all;}
    }
    check(fell<=4 && there>=all-6,"groups that run from a flood on a beach: "+std::to_string(there)+" of "+std::to_string(all)+" arrive in 30 s, "+std::to_string(fell)+" fall");
}

// a person who has to go the other way: round in less than 4.5 s, and off
static void t_about()
{
    int late = 0, fell = 0; double tm = 0.0;
    const double a[8] = {1.57,-1.57,2.6,-2.6,3.1,-3.1,2.0,-2.0};
    for(int k=0; k<16; ++k)
    {
        const bool f = k%2==1;
        sim s(f ? 1.66 : 1.80,f ? 62.0 : 80.0,f);
        double t = -1.0;
        const double q = a[k/2], v = k<8 ? 1.4 : 2.8;
        for(int n=0; n<8000; ++n)
        {
            s.m.vwant = n<500 ? vec2(0.0,0.0) : vec2(v*std::cos(q),v*std::sin(q)); s.m.hwant = n<500 ? 0.0 : q;
            s.water(0.0,vec::Zero()); s.step();
            if(n>500 && t<0.0 && std::fabs(std::remainder(s.b.heading()-q,2.0*pi))<0.35) t = (n-500)*s.h;
        }
        fell += s.m.falls()>0; late += t<0.0 || t>4.5; tm = std::max(tm,t);
    }
    check(late==0 && fell<=1,"turning about from standing, then walking or running: in up to "+num(tm,"%.1f")+" s, "+std::to_string(fell)+" of 16 fall");
}

// the whole body of a walker, on level ground, on slopes and in water: long steps, the feet side by side, the knee straight once in
// a step, the shoulders calm, the arms at the sides (the ranges of people who walk, with some room)
static void t_body()
{
    const struct {double H, M; bool f; double v, sl, d; const char *n;} P[7] = {{1.78,76.0,false,1.3,0.0,0.0,"on level ground"},{1.80,80.0,false,0.6,0.0,0.0,"slowly"},
        {1.66,62.0,true,1.2,0.15,0.0,"up a slope of 0.15"},{1.78,76.0,false,1.3,1.0/3.0,0.0,"up a slope of 1:3"},{1.70,68.0,false,1.3,-0.15,0.0,"down a slope of 0.15"},
        {1.35,30.0,false,1.1,0.2,0.0,"(a child) up a slope of 0.2"},{1.75,75.0,false,1.2,0.0,0.3,"in 0.3 m of water"}};
    for(const auto &w : P)
    {
        human_map g; g.size(140,60); g.dx = g.dy = 0.25;
        for(int j=0; j<60; ++j) for(int i=0; i<140; ++i) g.zg[g.id(i,j)] = 10.0+w.sl*(i+0.5)*0.25;
        sim s(w.H,w.M,w.f,0.0,&g);
        s.b.pos += vec(12.0,7.0,g.ground(12.0,7.0)); s.b.kinematics(); s.m.place(0.0);
        std::vector<double> ys, st, fw, kn[2], ab;
        double x0 = 0.0;
        for(int n=0; n<13000 && s.m.falls()==0; ++n)
        {
            for(auto &c : s.b.cp) g.contact(c.xw,c.g);
            if(w.d>0.0) for(auto &e : s.b.elem) {e.w.wet = true; e.w.zb = g.ground(e.xw(0),e.xw(1)); e.w.zs = e.w.zb+w.d; e.w.u.setZero();}
            s.m.vwant = vec2(n<400 ? 0.0 : w.v,0.0);
            s.step();
            if(n==4000) x0 = s.b.com(0);
            if(n>=4000 && n%10==0)
            {
                const vec d = s.b.seg[human_body::FOOT_L].x-s.b.seg[human_body::FOOT_R].x;
                const auto &R = s.b.seg[human_body::THORAX].R;
                ys.push_back(57.3*std::atan2(R(1,0),R(0,0))); st.push_back(std::fabs(d(0))/s.b.leg); fw.push_back(d(1)/s.b.leg);
                kn[0].push_back(57.3*s.b.q(human_body::KNEE_R)); kn[1].push_back(57.3*s.b.q(human_body::KNEE_L));
                ab.push_back(57.3*0.5*(s.b.q(human_body::SHO_R_R)+s.b.q(human_body::SHO_L_R)));
            }
        }
        if(s.m.falls()>0) {check(false,std::string("a walk ")+w.n+": a fall"); continue;}
        auto at = [](std::vector<double> x, double q) {std::sort(x.begin(),x.end()); return x[size_t(q*(x.size()-1))];};
        const double v = (s.b.com(0)-x0)/9.0, y = at(ys,0.97)-at(ys,0.03), L = at(st,0.95), f = at(fw,0.5), k = std::max(at(kn[0],0.03),at(kn[1],0.03)), a = at(ab,0.5);
        check(v>0.4 && y<32.0 && L>(w.v<0.8 ? 0.40 : 0.48) && f>0.02 && f<0.20 && k<27.0 && a<22.0,std::string("a walk ")+w.n+": "+num(v,"%.2f")+" m/s, the feet "+num(L,"%.2f")+
              " legs apart along and "+num(f,"%.2f")+" across, the knee down to "+num(k,"%.0f")+" deg, the shoulders turn over "+num(y,"%.0f")+" deg, the arms out by "+num(a,"%.0f")+" deg");
    }
}

// turning round on the spot and going off, in water to the knees and to the thighs: how long until the body faces the way
static void t_spin()
{
    for(double d : {0.0,0.37,0.60})
    {
        double sum = 0.0; int fell = 0;
        for(int k=0; k<6; ++k)
        {
            const bool f = k%2==1;
            const double H = (f ? 1.60 : 1.74)+0.02*k, hd = (k%4<2 ? 1.0 : -1.0)*(k%3==0 ? 2.7 : k%3==1 ? 1.9 : 1.2);
            sim s(H,23.0*H*H,f,0.0,nullptr,1.5);
            double tt = 12.0;
            for(int n=0; n<12000 && s.m.falls()==0; ++n)
            {
                const bool go = n>1000;
                s.m.hwant = go ? hd : 0.0; s.m.vwant = go ? vec2(1.1*std::cos(hd),1.1*std::sin(hd)) : vec2(0.0,0.0);
                s.water(d,vec::Zero()); s.step();
                if(go && std::fabs(std::remainder(s.b.heading()-hd,2.0*3.14159265358979))<0.35) {tt = 1.0e-3*n-1.0; break;}
            }
            sum += tt/6.0; fell += s.m.falls()>0;
        }
        check(fell<=1 && sum<4.5,"turning round, "+num(d,"%.2f")+" m of water: "+num(sum,"%.1f")+" s, "+std::to_string(fell)+" of 6 fall");
    }
}

// turning by 90 degrees and stopping while walking: how long it takes, the feet not farther apart than in a long step
static void t_turn()
{
    int fell = 0, n90 = 0, nst = 0; double t90 = 0.0, tst = 0.0, L = 0.0;
    for(int i=0; i<12; ++i)
    {
        const bool f = i%2==1, ch = i%6==4, stop = i>=6;
        const double H = ch ? 1.30 : f ? 1.66+0.01*i : 1.75+0.01*i, v = ch ? 1.0 : 1.2, hd = stop ? 0.0 : (i%4<2 ? 1.0 : -1.0)*pi/2.0, t0 = 3.5+0.09*i;
        sim s(H,(ch ? 16.0 : 23.0)*H*H,f,0.0,nullptr,1.5);
        double tt = 0.0;
        for(int n=0; n<13000 && s.m.falls()==0; ++n)
        {
            const double t = n*s.h, q = t<t0 ? 0.0 : hd, u = t<0.3 || (stop && t>t0) ? 0.0 : v;
            s.m.hwant = q; s.m.vwant = vec2(u*std::cos(q),u*std::sin(q));
            s.step();
            if(t<t0) continue;
            L = std::max(L,(s.b.sole(0)-s.b.sole(1)).head<2>().norm()/s.b.leg);
            if(stop ? s.b.vcom.head<2>().norm()>0.12 : std::fabs(std::remainder(s.b.heading()-hd,2.0*pi))>0.25) tt = t-t0;
        }
        if(s.m.falls()) {++fell; continue;}
        if(stop) {tst += tt; ++nst;} else {t90 += tt; ++n90;}
    }
    t90 /= std::max(1,n90); tst /= std::max(1,nst);
    check(fell<=1 && t90<3.0 && tst<2.6 && L<1.1,"round a corner (90 deg) in "+num(t90,"%.1f")+" s, to a stop in "+num(tst,"%.1f")+" s, the feet at most "+num(L,"%.2f")+" legs apart, "+std::to_string(fell)+" of 12 fall");
}

// the whole body of a walker against the measured one: hips and shoulders turn and tilt, the body sways over the foot that stands, the feet
// land side by side, and every step is like the last one (pelvis: Schwartz et al. 2008; trunk: motion capture database of Carnegie Mellon University)
static void t_whole()
{
    const struct {double H, M; bool f; double v; const char *n;} P[4] = {{1.80,80.0,false,1.3,"a man at 1.3 m/s"},{1.66,62.0,true,1.15,"a woman at 1.15 m/s"},{1.35,31.0,false,1.05,"a child at 1.05 m/s"},{1.75,75.0,false,1.0,"a man at 1.0 m/s"}};
    enum {PR, PY, TR, TY, SW, FY, NQ};
    for(const auto &w : P)
    {
        sim s(w.H,w.M,w.f);
        human_gait g; g.set(&s.b,w.v);
        std::vector<std::array<double,NQ>> F[2]; std::vector<double> yh; std::vector<int> land[2]; bool on[2] = {true,true}; int off[2] = {0,0};
        for(int n=0; n<10000; ++n)
        {
            s.m.vwant = vec2(n<300 ? 0.0 : w.v,0.0); s.m.hwant = 0.0; s.step();
            if(n<3000) continue;
            const int i = n-3000;
            const auto &Rp = s.b.seg[human_body::PELVIS].R, &Rt = s.b.seg[human_body::THORAX].R;
            yh.push_back(0.5*(s.b.seg[human_body::THIGH_R].x+s.b.seg[human_body::THIGH_L].x)(1)/s.b.leg);
            for(int k=0; k<2; ++k)
            {
                const double sg = k==0 ? 1.0 : -1.0;
                F[k].push_back({-sg*std::asin(Rp(2,1)),sg*std::atan2(Rp(1,0),Rp(0,0)),-sg*std::asin(Rt(2,1)),sg*std::atan2(Rt(1,0),Rt(0,0)),sg*yh.back(),-sg*s.b.seg[k==0 ? human_body::FOOT_R : human_body::FOOT_L].x(1)/s.b.leg});
                const bool c = s.b.footload[k]>(on[k] ? 0.01 : 0.05)*w.M*9.81;
                if(c && !on[k] && i-off[k]>150) land[k].push_back(i);
                if(!c && on[k]) off[k] = i;
                on[k] = c;
            }
        }
        const int N = 40; std::vector<std::array<double,N*NQ>> C;
        for(int k=0; k<2; ++k)
        for(size_t l=0; l+1<land[k].size(); ++l)
        {
            const int a = land[k][l], b = land[k][l+1]; double m = 0.0; std::array<double,N*NQ> c;
            for(int n=a; n<b; ++n) m += yh[n]/(b-a);
            for(int j=0; j<N; ++j)
            {
                const int n = a+(b-a)*j/N; const double mm = (m+(yh[b]-yh[a])*(double(j)/N-0.5))*(k==0 ? 1.0 : -1.0);
                for(int q=0; q<NQ; ++q) c[q*N+j] = F[k][n][q] + (q==SW ? -mm : q==FY ? mm : 0.0);
            }
            C.push_back(c);
        }
        if(s.m.falls()>0 || C.size()<6) {check(false,std::string("the whole body, ")+w.n+": a fall"); continue;}
        double e[NQ] = {}, d[NQ] = {};
        for(int q=0; q<NQ; ++q)
        for(int j=0; j<N; ++j)
        {
            if(q==FY && j>=0.6*N) continue;
            double m = 0.0, v = 0.0; for(const auto &c : C) m += c[q*N+j]/C.size(); for(const auto &c : C) v += std::pow(c[q*N+j]-m,2)/C.size();
            const double ph = double(j)/N, a = 2.0*pi*(ph+0.03), W = q==FY ? 0.6*N : N;
            const double t = q==PR ? g.list(ph) : q==PY ? g.yaw(ph) : q==TR ? g.lean(ph) : q==TY ? g.chest(ph) : q==SW ? 0.0231*std::cos(a)-0.0219*std::sin(a)+0.0026*std::cos(3.0*a)+0.0018*std::sin(3.0*a) : 0.055;
            e[q] += (m-t)*(m-t)/W; d[q] += v/W;
        }
        for(int q=0; q<NQ; ++q) {const double u = q<SW ? 57.3 : 100.0; e[q] = u*std::sqrt(e[q]); d[q] = u*std::sqrt(d[q]);}
        check(e[PR]<1.0 && e[PY]<2.5 && e[TR]<1.0 && e[TY]<2.5 && e[SW]<1.8 && e[FY]<1.5 && d[PR]<0.5 && d[PY]<1.5 && d[TY]<1.5 && d[SW]<0.5 && d[FY]<1.0,std::string("the whole body, ")+w.n+": hips "+num(e[PR],"%.1f")+" and "+num(e[PY],"%.1f")+
              ", shoulders "+num(e[TR],"%.1f")+" and "+num(e[TY],"%.1f")+" deg off the measured tilt and turn (rms), sway "+num(e[SW],"%.1f")+" and feet "+num(e[FY],"%.1f")+" % of the leg; from step to step "+num(d[PY],"%.1f")+" deg, "+num(d[SW],"%.1f")+" and "+num(d[FY],"%.1f")+" %");
    }
}

// up a ramp, dry and against a thin film of water that runs down
static void t_ramp()
{
    const struct {double sl, d, u; const char *n;} R[4] = {{0.0,0.035,2.5,"on level ground against 3.5 cm of water at 2.5 m/s"},{0.06,0.0,0.0,"up a slope of 0.06, dry"},
        {0.06,0.02,2.5,"up a slope of 0.06 against 2 cm of water at 2.5 m/s"},{0.125,0.02,2.5,"up a ramp of 1 : 8 against 2 cm of water at 2.5 m/s"}};
    const struct {double H, M; bool f;} P[3] = {{1.80,80.0,false},{1.66,62.0,true},{1.35,31.0,false}};
    for(const auto &r : R)
    {
        int fell = 0; double way = 1.0e9;
        for(int k=0; k<6; ++k)
        {
            human_map g; g.size(320,200); g.dx = g.dy = 0.25;
            for(int j=0; j<200; ++j) for(int i=0; i<320; ++i) g.zg[g.id(i,j)] = 20.0+r.sl*(i+0.5)*0.25;
            const auto &w = P[k%3]; sim s(w.H,w.M,w.f,0.0,&g);
            s.b.pos += vec(6.0,25.0,g.ground(6.0,25.0)); s.b.kinematics(); s.m.place(0.0);
            for(int n=0; n<20000; ++n)
            {
                const double t = n*s.h, a = 0.4*std::sin(2.0*pi*t/7.0+k), v = t<0.3 ? 0.0 : 1.3*std::sqrt(s.b.leg/0.93), q = 1.0+0.25*std::sin(2.0*pi*t/(0.6+0.15*k)+k);
                s.m.vwant = vec2(v*std::cos(a),v*std::sin(a)); s.m.hwant = a;
                for(auto &c : s.b.cp) g.contact(c.xw,c.g);
                for(auto &e : s.b.elem) {e.w.wet = r.d>0.0; e.w.zb = g.ground(e.xw(0),e.xw(1)); e.w.zs = e.w.zb+r.d*q; e.w.u = vec(-r.u*q,0.0,0.0);}
                s.step();
            }
            fell += s.m.falls(); way = std::min(way,s.b.vcom(0) != s.b.vcom(0) ? 0.0 : s.b.pos(0)-6.0);
        }
        check(fell<=1 && way>10.0,std::string("walking ")+r.n+": 6 walks of 20 s, "+std::to_string(fell)+" falls, the shortest way "+num(way,"%.1f")+" m");
    }
}

// pushed at the chest from eight sides, standing and walking, for a moment, for a second, and a pull that lets go: an adult who is fit
// stays up against all of them, the others against most
static void t_pushes()
{
    const struct {double H, M; bool f; double k;} P[4] = {{1.80,80.0,false,1.0},{1.66,62.0,true,1.0},{1.30,28.0,false,1.0},{1.68,70.0,true,0.75}};
    // the speed given by a shove of 0.2 s [m/s], or the push in parts of the weight
    const struct {int kind; bool walk; double A; int fit, all; const char *n;} K[8] = {{0,false,0.7,0,0,"a shove of 0.7 m/s, standing"},{1,false,0.10,0,0,"a push of 0.10 of the weight for 1 s, standing"},
        {2,false,0.10,0,1,"a pull of 0.10 of the weight that lets go, standing"},{0,true,0.4,0,1,"a shove of 0.4 m/s, walking"},{0,true,0.7,2,10,"a shove of 0.7 m/s, walking"},
        {1,true,0.06,0,1,"a push of 0.06 of the weight for 1 s, walking"},{1,true,0.10,1,6,"a push of 0.10 of the weight for 1 s, walking"},{2,true,0.06,0,2,"a pull of 0.06 of the weight that lets go, walking"}};
    for(const auto &w : K)
    {
        int nf = 0, na = 0;
        for(int j=0; j<32; ++j)
        {
            const auto &q = P[j%4];
            sim s(q.H,q.M,q.f); s.b.strength = q.k; s.m.fit = q.k;
            const double a = 0.25*pi*(j/4), v = w.walk ? 1.25*std::sqrt(s.b.leg/0.93) : 0.0, t0 = (w.walk ? 3.5 : 1.0)+0.25*(j%3);
            for(int n=0; n<int((t0+4.0)/s.h) && s.m.falls()==0; ++n)
            {
                const double t = n*s.h-t0; s.m.vwant = vec2(t<0.3-t0 ? 0.0 : v,0.0); s.m.hwant = 0.0;
                const double F = t<0.0 ? 0.0 : w.kind==0 ? (t<0.2 ? w.A*q.M/0.2 : 0.0) : w.kind==1 ? (t<1.0 ? w.A*q.M*9.81 : 0.0) : (t<2.0 ? w.A*q.M*9.81*std::min(1.0,t/0.5) : 0.0);
                s.b.Fext = vec(F*std::cos(a),F*std::sin(a),0.0); s.step();
            }
            if(s.m.falls()>0) {++na; nf += j%4<2;}
        }
        check(nf<=w.fit && na<=w.all,std::string(w.n)+", from 8 sides: "+std::to_string(nf)+" of 16 fit adults fall, "+std::to_string(na-nf)+" of 16 children and elderly");
    }
}

// nobody falls without a push: walks of 40 s with turns and stops on level ground, on a slope, in shallow water
static void t_ways()
{
    const struct {double sl, d; int lim; const char *n;} K[4] = {{0.0,0.0,1,"on level ground"},{0.16,0.0,2,"on a slope of up to 0.16"},{0.0,0.2,2,"in water of 0.2 of the height"},{0.16,0.2,2,"on a slope in water of 0.2 of the height"}};
    const struct {double H, M; bool f; double k;} P[4] = {{1.80,80.0,false,1.0},{1.66,62.0,true,1.0},{1.30,28.0,false,1.0},{1.68,70.0,true,0.67}};
    for(const auto &w : K)
    {
        int f = 0;
        for(int j=0; j<16; ++j)
        {
            unsigned int r = 100*j+7;
            auto U = [&r](double a, double b) {r = r*1664525u+1013904223u; return a+(b-a)*(r/4294967296.0);};
            const double a = U(0.0,2.0*pi), S = w.sl*U(0.6,1.0), sx = S*std::cos(a), sy = S*std::sin(a);
            human_body b; human_motor m; const auto &q = P[j%4];
            b.setup(q.H,q.M,q.f,0.98,1000.0,9.81,1.5,0.012); b.strength = q.k; b.place(0.0,0.0,0.0,0.0);
            m.setup(&b,[sx,sy](double x, double y) {return sx*x+sy*y;}); m.fit = q.k; m.place(0.0);
            for(auto &c : b.cp) {c.g.p = vec::Zero(); c.g.n = vec(-sx,-sy,1.0).normalized();}
            const double ls = std::sqrt(b.leg/0.93); double tc = 0.5, hd = 0.0, v = 1.2;
            for(int n=0; n<40000; ++n)
            {
                if(n*1.0e-3>tc) {tc += U(2.0,6.0); hd += U(-2.5,2.5); v = U(0.0,1.0)<0.3 ? 0.0 : std::min(w.d>0.0 ? 1.1 : 1.4,U(0.5,1.4))*ls;}
                m.hwant = std::atan2(std::sin(hd),std::cos(hd)); m.vwant = v*vec2(std::cos(hd),std::sin(hd));
                if(w.d>0.0) for(auto &e : b.elem) {e.w.wet = true; e.w.zb = sx*e.xw(0)+sy*e.xw(1); e.w.zs = e.w.zb+w.d*q.H; e.w.u.setZero();}
                m.control(1.0e-3); b.step(1.0e-3);
            }
            f += m.falls();
        }
        check(f<=w.lim,std::string("16 walks of 40 s with turns and stops ")+w.n+": "+std::to_string(f)+" falls");
    }
}

int main()
{
    {
        human_body b;
        b.setup(1.75,75.0,false,0.98,1000.0,9.81,1.1,0.012);
        double V = 0.0, M = 0.0;
        for(auto &e : b.elem) V += e.V;
        for(auto &s : b.seg) M += s.m;
        check(std::fabs(M-75.0)<1e-9 && std::fabs(V-75.0/980.0)<1e-9,"mass " + num(M) + " kg, volume " + num(1000.0*V) + " l");

        b.place(0.0,0.0,100.0,0.3);
        for(auto &c : b.cp) c.g.p = vec(0.0,0.0,-1000.0);
        for(auto &j : b.jnt) {j.lo = -100.0; j.hi = 100.0;}
        for(int k=0; k<human_body::NJ; ++k) b.qd(k) = 2.0*std::sin(1.7*k);
        b.om = vec(0.5,-1.0,2.0); b.vel = vec(1.0,0.0,3.0); b.kinematics();
        const vec v0 = b.vcom, L0 = b.hang;
        for(int n=0; n<500; ++n) b.step(1.0e-3);
        check((b.vcom-v0-vec(0.0,0.0,-9.81*0.5)).norm()<2.0e-3,"free flight: momentum, error " + num((b.vcom-v0-vec(0.0,0.0,-4.905)).norm(),"%.1e") + " m/s");
        check((b.hang-L0).norm()<0.01*L0.norm(),"free flight: angular momentum, error " + num(100.0*(b.hang-L0).norm()/L0.norm()) + " %");
    }
    {
        human_body b;
        b.setup(1.75,75.0,false,0.98,1000.0,9.81,1.1,0.012);
        b.place(0.0,0.0,1.6,0.0);
        for(auto &c : b.cp) c.g.p = vec(0.0,0.0,-10.0);
        for(int k=0; k<human_body::NJ; ++k) {b.kp(k) = 5.0; b.kd(k) = 1.0;}
        for(int n=0; n<20000; ++n) {for(auto &e : b.elem) {e.w.wet = true; e.w.zs = 3.0;} b.step(1.0e-3);}
        check(std::fabs(b.subm-0.98)<0.01 && b.seg[human_body::THORAX].R(2,2)>0.5,"afloat without muscles: submerged " + num(b.subm) + ", trunk upright " + num(b.seg[human_body::THORAX].R(2,2)));
    }

    struct walkcase {const char *what; double H, M; bool f; double v, d, vmin, vmax;};
    for(const walkcase &w : std::vector<walkcase>{{"stands",1.80,82.0,false,0.0,0.0,-0.02,0.02},{"walks 1.2 m/s",1.80,82.0,false,1.2,0.0,1.0,1.4},{"walks 1.2 m/s, woman",1.62,58.0,true,1.2,0.0,1.0,1.4},
         {"walks 0.8 m/s, child",1.35,32.0,false,0.8,0.0,0.6,1.0},{"wades 0.8 m/s in 0.45 m",1.80,82.0,false,0.8,0.45,0.6,1.0},{"wades 1.4 m/s in 0.1 m, woman",1.62,58.0,true,1.4,0.1,1.1,1.5},{"wades 0.5 m/s in 0.9 m",1.62,58.0,true,0.5,0.9,0.25,0.65}})
    {
        sim s(w.H,w.M,w.f);
        double x0 = 0.0;
        for(int n=0; n<10000; ++n)
        {
            const double t = n*s.h;
            s.water(w.d,vec::Zero());
            s.m.vwant = vec2(t>1.0 ? w.v*std::min(1.0,(t-1.0)/1.5) : 0.0,0.0);
            if(n==5000) x0 = s.b.com(0);
            s.step();
        }
        const double v = (s.b.com(0)-x0)/5.0;
        check(s.m.falls()==0 && v>w.vmin && v<w.vmax,std::string(w.what) + ": " + num(v) + " m/s, " + std::to_string(s.m.steps()) + " steps, " + std::to_string(s.m.falls()) + " falls");
    }
    // a push of 0.2 s: standing, from behind and from the side; walking, at eight instants of the gait
    for(int k=0; k<4; ++k)
    {
        const double F = k%2==0 ? 220.0 : 180.0;
        int fell = 0; const int N = k<2 ? 1 : 8;
        for(int i=0; i<N; ++i)
        {
            sim s(1.80,82.0,false);
            const double t0 = 5.0+0.12*i;
            for(int n=0; n<11000 && s.m.falls()==0; ++n)
            {
                const double t = n*s.h;
                s.m.vwant = vec2(k<2 ? 0.0 : 1.2,0.0);
                s.b.Fext = t>t0 && t<t0+0.2 ? (k%2==0 ? vec(F,0.0,0.0) : vec(0.0,F,0.0)) : vec(0.0,0.0,0.0);
                s.b.xext = vec(0.0,0.0,0.25);
                s.water(0.0,vec::Zero()); s.step();
            }
            if(s.m.falls()>0) ++fell;
        }
        check(k<2 ? fell==0 : fell<=2,"a push of " + num(0.2*F,"%.0f") + " Ns " + (k%2==0 ? "from behind" : "from the side") + (k<2 ? ", standing" : ", walking") + ": falls " + std::to_string(fell) + " of " + std::to_string(N));
    }
    for(int k=0; k<2; ++k)
    {
        sim s(1.75,75.0,false);
        s.b.q.setZero(); s.b.qd.setZero();
        s.b.quat = Eigen::Quaterniond(Eigen::AngleAxisd(k==0 ? 1.5 : -1.5,vec::UnitY()));
        s.b.pos = vec(0.0,0.0,0.25);
        s.b.kinematics();
        s.m.place(0.0);
        s.m.force(human_motor::DOWN);
        double t = -1.0;
        for(int n=0; n<15000 && t<0.0; ++n)
        {
            s.step();
            if(s.m.mode()==human_motor::STAND && s.m.since()>1.0 && s.b.com(2)>0.8) t = n*s.h;
        }
        check(t>0.0,std::string("gets up from the ") + (k==0 ? "front" : "back") + " in " + num(t,"%.1f") + " s");
    }
    {
        sim s(1.80,80.0,false);
        s.b.pos(2) += 0.95; s.b.kinematics();
        s.m.place(0.0);
        s.m.swim = true; s.m.vwant = vec2(1.0,0.0); s.m.hwant = 0.6;
        vec x0; double air = 0.0;
        for(int n=0; n<20000; ++n)
        {
            s.water(2.5,vec::Zero());
            if(n==10000) x0 = s.b.com;
            if(n>10000 && s.b.airway()(2)<2.5) air += s.h;
            s.step();
        }
        const vec d = s.b.com-x0;
        const double v = d.head<2>().norm()/10.0, a = std::atan2(d(1),d(0));
        check(v>0.3 && std::fabs(a-0.6)<0.35,"swims " + num(v) + " m/s, direction " + num(a) + " (wanted 0.600), the mouth in the water " + num(10.0*air,"%.0f") + " % of the time");
    }
    {
        // depth, height, mass, critical velocity measured
        const std::vector<std::array<double,4>> E = {{0.60,1.95,100.0,2.00},{0.90,1.95,100.0,1.40},{1.05,1.95,100.0,1.00},{0.80,1.62,57.0,1.10},{0.60,1.82,94.0,1.90},{1.07,1.82,94.0,1.00},{0.33,1.70,68.2,2.60}};
        double mean = 0.0, worst = 0.0;
        for(const auto &e : E)
        {
            const double U = critical(e[1],e[2],e[0]), r = U/e[3]-1.0;
            mean += r/E.size(); worst = std::max(worst,std::fabs(r));
            std::printf("        depth %.2f m, %.2f m, %5.1f kg: loses the footing at %.2f m/s, measured %.2f\n",e[0],e[1],e[2],U,e[3]);
        }
        check(std::fabs(mean)<0.15 && worst<0.30,"critical velocity against 7 flume tests: mean " + num(100.0*mean,"%+.0f") + " %, largest deviation " + num(100.0*worst,"%.0f") + " %");
    }
    {
        // walking off at once in 0.9 m of water: the weight goes over to the standing leg, the body does not fall back
        sim s(1.75,70.0,false);
        double back = 0.0;
        for(int n=0; n<12000; ++n) {s.water(0.9,vec::Zero()); s.m.vwant = vec2(0.6,0.0); s.step(); back = std::min(back,s.b.com(0));}
        check(s.m.falls()==0 && back>-0.05 && s.b.com(0)>2.5,"walks off in 0.9 m: " + num(s.b.com(0)/12.0) + " m/s, back at most " + num(-back) + " m");
    }
    {
        // the gait at 1.3 m/s: long steps, both feet on the ground between them, the knee bends in the swing, the hip extends
        sim s(1.75,75.0,false);
        double x0 = 0.0, knee = 0.0, hip = 1.0, both = 0.0; int n0 = 0;
        for(int n=0; n<10000; ++n)
        {
            s.m.vwant = vec2(n<300 ? 0.0 : 1.3,0.0); s.step();
            if(n==4000) {x0 = s.b.com(0); n0 = s.m.steps();}
            if(n>=4000)
            {
                knee = std::max(knee,s.b.q(human_body::KNEE_R)); hip = std::min(hip,s.b.q(human_body::HIP_R_P));
                both += (s.b.footload[0]>15.0 && s.b.footload[1]>15.0)/6000.0;
            }
        }
        const double L = (s.b.com(0)-x0)/std::max(1,s.m.steps()-n0);
        check(s.m.falls()==0 && L>0.50 && knee>0.75 && hip<-0.08 && both>0.12 && both<0.30,"gait at 1.3 m/s: steps of " + num(L,"%.2f") + " m, both feet down "
              + num(100.0*both,"%.0f") + " %, knee " + num(57.3*knee,"%.0f") + " deg in the swing, hip " + num(57.3*hip,"%.0f") + " deg at the end of the stance");
    }
    // a slope of 0.2: up, across, down
    for(int k=0; k<3; ++k)
    {
        human_map g; g.size(120,120); g.dx = g.dy = 0.25;
        for(int j=0; j<120; ++j) for(int i=0; i<120; ++i) g.zg[g.id(i,j)] = 0.2*(i+0.5)*0.25;
        const double hd = k*0.5*3.14159265358979;
        sim s(1.75,75.0,false,hd,&g);
        s.b.pos += vec(15.0,15.0,g.ground(15.0,15.0)); s.b.kinematics(); s.m.place(hd);
        for(int n=0; n<12000; ++n)
        {
            for(auto &c : s.b.cp) g.contact(c.xw,c.g);
            s.m.vwant = (n<1000 ? 0.0 : 1.2)*vec2(std::cos(hd),std::sin(hd));
            s.step();
        }
        const double v = ((s.b.com(0)-15.0)*std::cos(hd)+(s.b.com(1)-15.0)*std::sin(hd))/11.0;
        check(s.m.falls()==0 && v>0.5,std::string("a slope of 0.2, ") + (k==0 ? "up" : k==1 ? "across" : "down") + ": " + num(v) + " m/s, " + std::to_string(s.m.falls()) + " falls");
    }
    // thrown down in water that flows: up again where a person can stand, not where the current is too strong
    for(int k=0; k<2; ++k)
    {
        const double d = 0.45, u = k==0 ? 0.7 : 2.6;
        sim s(1.75,75.0,false);
        s.b.quat = Eigen::Quaterniond(Eigen::AngleAxisd(1.5,vec::UnitY()))*Eigen::Quaterniond(Eigen::AngleAxisd(0.8,vec::UnitZ()));
        s.b.pos = vec(0.0,0.0,0.4); s.b.kinematics(); s.m.place(0.0); s.m.force(human_motor::DOWN);
        double t = -1.0;
        for(int n=0; n<12000 && t<0.0; ++n)
        {
            s.water(d,vec(u,0.0,0.0)); s.m.hwant = s.m.head(); s.step();
            if(s.m.mode()==human_motor::STAND && s.m.since()>2.0 && s.b.com(2)>0.8) t = n*s.h;
        }
        check(k==0 ? t>0.0 : t<0.0,k==0 ? "up again in 0.45 m, 0.7 m/s in " + num(t,"%.1f") + " s" : std::string("does not get up in 0.45 m, 2.6 m/s"));
    }
    {
        // a restart in the middle of a walk through a current
        sim a(1.75,75.0,false);
        auto run = [](sim &s, int n0, int n1) {for(int n=n0; n<n1; ++n) {s.water(0.5,vec(0.0,0.5,0.0)); s.m.vwant = vec2(0.7,0.0); s.step();}};
        run(a,0,4321);
        std::vector<double> v; a.b.pack(v); a.m.pack(v);
        sim c(1.75,75.0,false);
        const double *p = v.data(); c.b.unpack(p); c.m.unpack(p);
        run(a,4321,7000); run(c,4321,7000);
        check(p==v.data()+v.size() && (a.b.pos-c.b.pos).norm()==0.0 && (a.b.q-c.b.q).norm()==0.0,"restart: difference " + num((a.b.pos-c.b.pos).norm() + (a.b.q-c.b.q).norm(),"%.1e"));
    }
    {
        // and while somebody catches a push
        sim a(1.75,75.0,false);
        auto run = [](sim &s, int n0, int n1) {for(int n=n0; n<n1; ++n) {s.b.Fext = vec(0.0,n>=3000 && n<4000 ? 70.0 : 0.0,0.0); s.m.vwant = vec2(1.2,0.0); s.step();}};
        run(a,0,3800);
        std::vector<double> v; a.b.pack(v); a.m.pack(v);
        sim c(1.75,75.0,false);
        const double *p = v.data(); c.b.unpack(p); c.m.unpack(p);
        run(a,3800,6000); run(c,3800,6000);
        check(p==v.data()+v.size() && (a.b.pos-c.b.pos).norm()==0.0 && (a.b.q-c.b.q).norm()==0.0,"restart while a push is caught: difference " + num((a.b.pos-c.b.pos).norm() + (a.b.q-c.b.q).norm(),"%.1e"));
    }
    {
        human_map g; g.size(60,40); g.dx = g.dy = 0.5;
        // a wall 2.5 m high with a gap at the top, a kerb of 0.15 m
        for(int j=0; j<32; ++j) for(int i=30; i<32; ++i) g.zg[g.id(i,j)] = 2.5;
        for(int j=0; j<40; ++j) for(int i=50; i<60; ++i) g.zg[g.id(i,j)] = 0.15;
        human_body::ground q;
        g.contact(vec(14.9,5.0,1.0),q);
        check(std::fabs(q.dw-0.1)<1e-12 && q.nw(0)==-1.0,"wall 0.1 m ahead: distance " + num(q.dw));
        g.contact(vec(15.1,5.0,1.0),q);
        check(std::fabs(q.dw+0.1)<1e-12 && q.nw(0)==-1.0 && q.p(2)<0.01,"0.1 m in the wall: distance " + num(q.dw));
        g.contact(vec(25.0,5.0,0.1),q);
        check(q.dw>1.0 && std::fabs(q.p(2)-0.075)<1e-12,"kerb: a step, not a wall");

        sim s(1.75,75.0,false,0.0,&g);
        s.b.pos += vec(5.0,3.0,0.0); s.b.kinematics(); s.m.place(0.0);
        human_brain B; B.refuges = {{27.0,3.0,1.0}}; B.warned = 0.0; B.react = 0.0; B.setup(&s.b,&s.m,&g);
        double ymax = 0.0; int n = 0;
        for(; n<60000 && B.act()!=human_brain::ARRIVED; ++n)
        {
            for(auto &c : s.b.cp) g.contact(c.xw,c.g);
            B.decide(n*s.h,s.h,s.m);
            s.step();
            ymax = std::max(ymax,s.b.com(1));
        }
        check(B.act()==human_brain::ARRIVED && s.m.falls()==0 && ymax>15.9,"to a refuge around a wall and over a kerb in " + num(n*s.h,"%.1f") + " s, " + std::to_string(s.m.falls()) + " falls");

        // cars: a row of them across the way with one gap of 0.9 m; one that comes along it; one that pushes
        {
            human_map f; f.size(80,48); f.dx = f.dy = 0.25;
            auto box = [](double x, double y, double head, double v) {human_brain::box k; k.x = vec2(x,y); k.c = std::cos(head); k.s = std::sin(head); k.a = 2.3; k.b = 0.9; k.v = v*vec2(k.c,k.s); return k;};
            const double h2 = 0.5*3.14159265358979;
            int through = 0, clear = 0, fell = 0;
            for(int r=0; r<10; ++r)
            {
                sim c(1.60+0.03*r,60.0+2.5*r,r%2==1,0.0,&f);
                c.b.pos += vec(3.0+0.13*r,2.2+0.35*r,0.0); c.b.kinematics(); c.m.place(0.0);
                human_brain D; D.refuges = {{17.0,3.0,1.0}}; D.warned = 0.0; D.react = 0.0; D.setup(&c.b,&c.m,&f);
                D.cars = {box(9.0,1.9,h2,0.0),box(9.0,7.4,h2,0.0)};
                double in = 1.0;
                for(int k=0; k<40000 && D.act()!=human_brain::ARRIVED; ++k)
                {
                    for(auto &q : c.b.cp) f.contact(q.xw,q.g);
                    D.decide(k*c.h,c.h,c.m);
                    c.step();
                    for(const auto &q : D.cars) in = std::min(in,q.dist(c.b.com.head<2>()));
                }
                through += D.act()==human_brain::ARRIVED; clear += in>0.0; fell += c.m.falls()>0;
            }
            // (no contact with the cars in this check: who is less than 0 from one would have leant on it)
            check(through==10 && clear>=8 && fell<=1,"through the gap of 0.9 m between two cars: " + std::to_string(through) + " of 10 persons, " + std::to_string(clear) + " clear of both, " + std::to_string(fell) + " fall");

            sim e(1.75,75.0,false,0.0,&f);
            e.b.pos += vec(12.0,6.0,0.0); e.b.kinematics(); e.m.place(0.0);
            human_brain G; G.task = human_brain::STAND; G.setup(&e.b,&e.m,&f);
            double in = 9.0;
            for(int m=0; m<6000; ++m)
            {
                G.cars = {box(1.0+2.0*m*e.h,6.3,0.0,2.0)};
                for(auto &q : e.b.cp) f.contact(q.xw,q.g);
                G.decide(m*e.h,e.h,e.m);
                e.step();
                in = std::min(in,G.cars[0].dist(e.b.com.head<2>()));
            }
            check(in>0.1 && e.m.falls()==0,"steps out of the way of a car at 2 m/s: it passes " + num(in,"%.2f") + " m beside");

            sim o(1.75,75.0,false);
            vec J = vec::Zero();
            for(int m=0; m<3000; ++m)
            {
                const double x = -0.40+0.8*m*o.h;
                for(auto &q : o.b.cp) if(q.xw(2)<1.0) {q.g.car = 0; q.g.dw = q.xw(0)-x; q.g.nw = vec::UnitX(); q.g.pw = q.xw; q.g.vc = vec(0.8,0.0,0.0);} else {q.g.car = -1; q.g.dw = 1.0e20;}
                o.step();
                for(auto &q : o.b.cp) if(q.g.car==0) J += q.Fc*o.h;
            }
            check(o.b.com(0)>1.5 && J(0)>40.0,"a car at 0.8 m/s pushes a person along: " + num(o.b.com(0),"%.2f") + " m in 3 s, the push " + num(J(0),"%.0f") + " Ns");
        }

        // the direct way through deep fast water, a longer one dry: once it is seen, the person goes around
        human_map w; w.size(60,40); w.dx = w.dy = 0.5;
        for(int j=0; j<30; ++j) for(int i=24; i<34; ++i) {w.wet[w.id(i,j)] = 1; w.zs[w.id(i,j)] = 0.8; w.v[w.id(i,j)] = -2.0;}
        sim r(1.75,75.0,false,0.0,&w);
        r.b.pos += vec(5.0,3.0,0.0); r.b.kinematics(); r.m.place(0.0);
        human_brain R; R.refuges = {{27.0,3.0,1.0}}; R.warned = 0.0; R.react = 0.0; R.setup(&r.b,&r.m,&w);
        ymax = 0.0;
        double tin = 0.0;
        for(n=0; n<60000 && R.act()!=human_brain::ARRIVED; ++n)
        {
            for(auto &c : r.b.cp) w.contact(c.xw,c.g);
            R.decide(n*r.h,r.h,r.m);
            r.step();
            ymax = std::max(ymax,r.b.com(1));
            const size_t a = w.at(r.b.com(0),r.b.com(1));
            if(w.depth(a)>0.1) tin += r.h;
        }
        check(R.act()==human_brain::ARRIVED && ymax>14.8 && tin<1.0,"around the flood instead of through it: " + num(n*r.h,"%.1f") + " s, of these in the fast water " + num(tin,"%.1f") + " s");
    }

    // set down in deep water with a current across, facing each way: swims where it wants to go (90 degrees)
    for(double d : {1.3,2.0})
    {
        double way = 1.0e20;
        for(int k=0; k<4; ++k)
        {
            sim s(1.75,72.0,false,0.5*3.14159265*k);
            human_map g; g.size(300,300); g.x0 = g.y0 = -30.0; g.dx = g.dy = 0.2;
            for(size_t c=0; c<g.zg.size(); ++c) {g.zs[c] = d; g.wet[c] = 1; g.u[c] = 0.3;}
            human_brain B; B.task = human_brain::WALK; B.wdir = 0.5*3.14159265; B.hvmax = 0.0045*s.b.H*s.b.M; B.setup(&s.b,&s.m,&g);
            for(int n=0; n<25000; ++n) {s.water(d,vec(0.3,0.0,0.0)); B.decide(n*s.h,s.h,s.m); s.step();}
            way = std::min(way,s.b.com(1));
        }
        check(way>2.5,"set down in "+num(d)+" m of water, facing four ways: at least "+num(way)+" m on the way in 25 s");
    }

    // in water in which the feet reach the ground, leant back, upright and lying the wrong way round, a current across: onto the way
    for(double d : {1.02,1.15})
    {
        double worst = 1.0e20;
        for(double tilt : {-0.7,0.0,1.2})
        for(int k=0; k<4; ++k)
        {
            const double H = 1.82;
            sim s(H,84.0,false,0.5*3.14159265*k);
            s.b.quat = (s.b.quat*Eigen::Quaterniond(Eigen::AngleAxisd(tilt,vec::UnitY()))).normalized();
            s.b.pos(2) = std::max(0.15+0.5*H*std::cos(tilt),d-0.25-0.35*H*std::cos(tilt)); s.b.kinematics();
            s.m.force(human_motor::SWIM); s.m.swim = true; s.m.hwant = 0.5*3.14159265; s.m.vwant = vec2(0.0,0.6);
            double y0 = 0.0;
            for(int n=0; n<14000; ++n) {if(n==5000) y0 = s.b.com(1); s.water(d,vec(0.6,0.0,0.0)); s.step();}
            worst = std::min(worst,(s.b.com(1)-y0)/9.0);
        }
        check(worst>0.25,"a tall man swims off in "+num(d)+" m of water from any attitude: at least "+num(worst)+" m/s across a current of 0.6 m/s");
    }

    // waves of 4 s, 0.5 m high, over 0.65 m of water (and 0.80 m for the taller one): up again on the own feet, no swimming
    double upmean = 0.0;
    for(int k=0; k<3; ++k)
    {
        sim s(k!=1 ? 1.80 : 1.65,k!=1 ? 80.0 : 62.0,k==1,3.14159265);
        const double d0 = k==2 ? 0.80 : 0.65;
        human_map g; g.size(600,40); g.x0 = -30.0; g.y0 = -2.0; g.dx = g.dy = 0.1;
        human_brain B; B.task = human_brain::STAND; B.hvmax = 0.0045*s.b.H*s.b.M; B.setup(&s.b,&s.m,&g);
        double up = 0.0, sw = 0.0; int back = 0; bool off = false;
        for(int n=0; n<30000; ++n)
        {
            const double t = n*s.h;
            // a steep front that runs along x at 3 m/s, falling off behind it
            auto wave = [&](double x) {const double a = t-3.0-x/3.0, r = a<0.0 ? 4.0 : std::fmod(a,4.0); return r<0.25 ? r/0.25 : (r<1.6 ? 1.0-(r-0.25)/1.35 : 0.0);};
            auto dep = [&](double x) {return d0+0.50*wave(x);};
            auto vel = [&](double x) {return -0.35+1.55*wave(x);};
            if(n%50==0)
            for(int i=0; i<g.nx; ++i)
            for(int j=0; j<g.ny; ++j)
            {
                const size_t c = g.id(i,j); const double x = g.x0+(i+0.5)*g.dx;
                g.wet[c] = 1; g.zs[c] = dep(x); g.u[c] = vel(x);
            }
            for(auto &e : s.b.elem) {e.w.wet = true; e.w.zb = 0.0; e.w.zs = dep(e.xw(0)); e.w.u = vec(vel(e.xw(0)),0.0,0.0);}
            B.decide(t,s.h,s.m);
            s.step();
            const int m = s.m.mode();
            const bool on = m==human_motor::STAND || m==human_motor::WALK;
            if(!on) off = true;
            else if(off && s.m.since()>0.5) {++back; off = false;}
            if(t>5.0 && s.b.seg[human_body::THORAX].R(2,2)>0.8) up += s.h/25.0;
            if(m==human_motor::SWIM) sw += s.h;
        }
        upmean += up/3.0;
        check(up>0.35 && sw<0.5,std::string("in waves, ")+(k!=1 ? "man" : "woman")+" in "+num(d0)+" m: upright "+num(100.0*up)+" % of the time, back on the feet "+std::to_string(back)+" times, swims "+num(sw)+" s");
    }
    check(upmean>0.6,"in waves, the three of them: upright "+num(100.0*upmean,"%.0f")+" % of the time");

    // bracing: one foot ahead of the other, and steady
    {
        sim s(1.78,78.0,false);
        for(int n=0; n<6000; ++n) {s.m.brace = n>1000 ? 1.0 : 0.0; s.water(0.0,vec::Zero()); s.step();}
        const double ah = std::fabs(s.b.sole(1)(0)-s.b.sole(0)(0));
        check(s.m.falls()==0 && ah>0.12 && ah<0.60 && s.m.mode()==human_motor::STAND && s.b.vcom.norm()<0.05,"braced: the feet "+num(ah,"%.2f")+" m apart along the push, "+std::to_string(s.m.steps())+" steps");
    }

    // the front of a bore, 0.25 m deep and 2.3 m/s, reaches a person who braces: both feet stay down, no fall (the flume tests: 2.6 m/s in 0.33 m)
    {
        int fell = 0, steps = 0;
        for(int k=0; k<6; ++k)
        {
            sim s(k%2==0 ? 1.70 : 1.80,k%2==0 ? 65.0 : 80.0,k%2==0,3.14159265,nullptr,1.5);
            for(int n=0; n<10000 && s.m.falls()==0; ++n)
            {
                const double r = std::min(1.0,std::max(0.0,(n*s.h-3.0)/0.4));
                s.m.brace = n*s.h>2.0+0.3*k ? 1.0 : 0.0; s.m.hwant = 3.14159265;
                s.water(0.25*r,vec(2.3,0.0,0.0)); s.step();
            }
            if(s.m.falls()>0) ++fell;
            steps += s.m.steps();
        }
        check(fell==0,"a bore of 0.25 m and 2.3 m/s against persons who brace: "+std::to_string(fell)+" of 6 fall, "+std::to_string(steps)+" steps");
    }

    // knocked over in deeper water, with a current: the feet down and up again
    {
        int up = 0, down = 0; double tm = 0.0;
        for(double d : {0.70,0.85,1.00})
        for(int k=0; k<4; ++k)
        {
            const bool f = k%2==1; const double M = f ? 61.0 : 78.0, a = 1.571*k;
            sim s(f ? 1.66 : 1.80,M,f);
            double tf = -1.0, tu = -1.0;
            for(int n=0; n<14000 && tu<0.0; ++n)
            {
                const double t = n*s.h;
                s.water(d,vec(0.4*std::min(1.0,t),0.0,0.0));
                s.b.xext = vec(0.0,0.0,0.3); s.b.Fext = t>2.0 && t<2.4 ? vec(7.0*M*std::cos(a),7.0*M*std::sin(a),0.0) : vec(0.0,0.0,0.0);
                s.step();
                if(tf<0.0 && s.m.falls()>0) tf = t;
                if(tf>0.0 && (s.m.mode()==human_motor::STAND || s.m.mode()==human_motor::WALK) && s.b.seg[human_body::THORAX].R(2,2)>0.9) tu = t;
            }
            if(tf>0.0) {++down; if(tu>0.0) {++up; tm = std::max(tm,tu-tf);}}
        }
        check(down>8 && up==down,"knocked over in water of 0.70 to 1.00 m with 0.4 m/s: "+std::to_string(up)+" of "+std::to_string(down)+" up again, the last after "+num(tm,"%.1f")+" s");
    }

    // the slope of a dike, 1 : 3, on dry ground: up, slantwise, across, down
    {
        int fell = 0; double vu = 0.0; int nu = 0;
        human_map g; g.size(160,160); g.dx = g.dy = 0.25;
        for(int j=0; j<160; ++j) for(int i=0; i<160; ++i) g.zg[g.id(i,j)] = (i+0.5)*0.25/3.0;
        const double dir[6] = {0.0,0.785,-0.785,1.571,2.356,3.1416};
        for(int k=0; k<18; ++k)
        {
            const bool f = k%2==1; const double H = f ? 1.66 : 1.80, a = k<12 ? dir[k/2] : 0.05*(k-14.5);
            sim s(H,(f ? 22.0 : 24.0)*H*H,f,a,&g);
            s.b.pos += vec(20.0,20.0,g.ground(20.0,20.0)); s.b.kinematics(); s.m.place(a);
            for(int n=0; n<12000 && s.m.falls()==0; ++n)
            {
                for(auto &c : s.b.cp) g.contact(c.xw,c.g);
                s.m.hwant = a; s.m.vwant = (n<1000 ? 0.0 : 1.2)*vec2(std::cos(a),std::sin(a));
                s.water(0.0,vec::Zero()); s.step();
            }
            if(s.m.falls()>0) ++fell; else if(k<2 || k>=12) {vu += (s.b.com(0)-20.0)/11.0; ++nu;}
        }
        check(fell<=2 && nu>=7 && vu/std::max(1,nu)>0.35,"a dike of 1 : 3 up, slantwise, across and down: "+std::to_string(fell)+" of 18 fall, up at "+num(vu/std::max(1,nu),"%.2f")+" m/s");
    }

    // men, women and children who flee: they start on the dike or at its foot and find their way to the crest
    {
        int fell = 0, up = 0; double T = 0.0;
        human_map g; g.size(320,96); g.dx = g.dy = 0.125;
        for(int j=0; j<96; ++j) for(int i=0; i<320; ++i) g.zg[g.id(i,j)] = std::clamp(((i+0.5)*0.125-24.0)/3.0,0.0,3.0);
        for(int k=0; k<12; ++k)
        {
            const int who = k%3; const double H = who==0 ? 1.80 : who==1 ? 1.66 : 1.28+0.02*k;
            sim s(H,(who==0 ? 24.0 : who==1 ? 22.0 : 16.0)*H*H,who==1,0.0,&g);
            const double x = 22.5+0.55*k, y = 1.5+(5*k%12)*0.75;
            s.b.pos += vec(x,y,g.ground(x,y)); s.b.kinematics(); s.m.place(0.0);
            human_brain q; q.refuges = {{35.2,6.5,1.6}}; q.warned = 0.0; q.react = 0.0; q.speed = 1.4; q.srun = 2.3;
            q.setup(&s.b,&s.m,&g);
            double t = 0.0;
            for(int n=0; n<30000 && q.act()!=human_brain::ARRIVED; ++n)
            {
                t = n*s.h;
                for(auto &c : s.b.cp) g.contact(c.xw,c.g);
                s.water(0.0,vec::Zero()); q.decide(t,s.h,s.m); s.step();
            }
            if(s.m.falls()>0) ++fell;
            if(q.act()==human_brain::ARRIVED) {++up; T += t;}
        }
        check(fell<=2 && up>=11,"men, women and children flee up the dike: "+std::to_string(up)+" of 12 on the crest after "+num(T/std::max(1,up),"%.0f")+" s, "+std::to_string(fell)+" fell on the way");
    }

    // wading through still water, ankle to waist deep: nobody falls or is lifted off the feet
    {
        int lost = 0; double r = 0.0;
        const double d[4] = {0.20,0.45,0.75,0.90}, v[4] = {1.20,0.90,0.75,0.60};
        for(int n=0; n<4; ++n)
        for(int k=0; k<4; ++k)
        {
            const bool f = k%2==1; const double H = f ? 1.66+0.02*k : 1.80+0.02*k;
            sim s(H,(f ? 22.0 : 24.0)*H*H,f);
            double x0 = 0.0; bool on = true;
            for(int i=0; i<12000 && on; ++i)
            {
                s.m.vwant = vec2(i<500 ? 0.0 : v[n],0.0);
                s.water(d[n],vec::Zero()); s.step();
                if(i==4000) x0 = s.b.com(0);
                on = s.m.falls()==0 && s.m.mode()!=human_motor::FLOAT;
            }
            if(!on) ++lost; else r += (s.b.com(0)-x0)/8.0/v[n];
        }
        check(lost<=1 && r/(16-lost)>0.75,"wading in 0.20 to 0.90 m: "+std::to_string(lost)+" of 16 lose their feet, at "+num(100.0*r/std::max(1,16-lost),"%.0f")+" % of the speed they want");
    }

    // stopping in 0.9 m of water and on again: the feet carry little there and slip round, the hands keep the body straight
    {
        int lost = 0, round = 0;
        for(int k=0; k<16; ++k)
        {
            const bool f = k%2==1; const double H = (f ? 1.60 : 1.74)+0.009*k;
            sim s(H,(21.0+0.37*k)*H*H,f);
            double a = 0.0; bool on = true;
            for(int i=0; i<12000 && on; ++i)
            {
                const bool stop = i>2000+75*k && i<3200+75*k;
                s.m.brace = stop ? 1.0 : 0.0; s.m.hwant = 0.0; s.m.vwant = vec2(i<500 || stop ? 0.0 : (f ? 0.68 : 0.80),0.0);
                s.water(0.9,vec::Zero()); s.step();
                a = std::max(a,std::fabs(s.b.heading())); on = s.m.falls()==0 && s.m.mode()!=human_motor::FLOAT;
            }
            if(!on) ++lost;
            if(a>0.8) ++round;
        }
        check(lost<=1 && round==0,"stopping and going on in 0.9 m: "+std::to_string(round)+" of 16 turn round, "+std::to_string(lost)+" lose their feet");
    }

    // thrown over in 0.75 and 0.90 m of water, at rest and with 0.6 m/s across: up again and on, not left lying or swimming on the ground
    {
        double longest = 0.0, way = 0.0; int n = 0;
        for(const double d : {0.75,0.90}) for(const double u : {0.0,0.6}) for(int k=0; k<4; ++k)
        {
            const bool f = k%2==1; const double H = f ? 1.66 : 1.80, M = f ? 61.0 : 78.0, a = 1.6*k;
            human_map g; g.size(200,200); g.dx = g.dy = 0.25;
            for(size_t c=0; c<g.zg.size(); ++c) {g.zs[c] = d; g.wet[c] = 1; g.v[c] = u;}
            sim s(H,M,f,0.0,&g); s.b.pos += vec(10.0,10.0,0.0); s.b.kinematics(); s.m.place(0.0);
            human_brain q; q.task = human_brain::WALK; q.wdir = 0.0; q.hvmax = 0.0045*H*M; q.setup(&s.b,&s.m,&g);
            double un = 0.0, x0 = 0.0;
            for(int i=0; i<24000; ++i)
            {
                const double t = i*s.h;
                for(auto &c : s.b.cp) g.contact(c.xw,c.g);
                s.water(d,vec(0.0,u*std::min(1.0,t),0.0));
                s.b.Fext = t>3.0 && t<3.4 ? vec(7.0*M*std::cos(a),7.0*M*std::sin(a),0.0) : vec::Zero(); s.b.xext = vec(0.0,0.0,0.3);
                if(i==4000) x0 = s.b.com(0);
                q.decide(t,s.h,s.m); s.step();
                un = t>4.0 && s.b.airway()(2)<d ? un+s.h : 0.0; longest = std::max(longest,un);
            }
            way += s.b.com(0)-x0; ++n;
        }
        check(longest<6.0 && way/n>2.0,"thrown over in 0.75 and 0.90 m, still water and 0.6 m/s: mouth under water at most "+num(longest,"%.1f")+" s, "+num(way/n,"%.1f")+" m on after 20 s");
    }

    // a push from the side while walking (0.45 m/s in 0.2 s)
    {
        int fell = 0;
        for(int k=0; k<16; ++k)
        {
            const bool f = k%2==1; const double M = f ? 61.0 : 78.0, F = 0.45*M/0.2*(k%4<2 ? 1.0 : -1.0), t0 = 3.5+0.07*k;
            sim s(f ? 1.66 : 1.80,M,f);
            for(int n=0; n<13000 && s.m.falls()==0; ++n)
            {
                const double t = n*s.h;
                s.m.vwant = vec2(t<0.3 ? 0.0 : 1.2,0.0);
                s.b.xext = vec(0.0,0.0,0.25); s.b.Fext = vec(0.0,t>t0 && t<t0+0.2 ? F : 0.0,0.0);
                s.water(0.0,vec::Zero()); s.step();
            }
            if(s.m.falls()>0) ++fell;
        }
        check(fell<=7,"pushed from the side while walking: "+std::to_string(fell)+" of 16 fall");
    }

    // a bore runs after a person on a dry street: it runs, and is farther along than walking
    {
        double way[2] = {0.0,0.0}; int ran = 0, falls = 0;
        for(int k=0; k<2; ++k)
        {
            sim s(1.80,80.0,false);
            human_map g; g.size(600,30); g.x0 = -40.0; g.y0 = -3.0; g.dx = g.dy = 0.2;
            human_brain B; B.task = human_brain::EVACUATE; B.refuges.push_back({70.0,0.0,1.0}); B.react = 1.0; B.srun = k==0 ? 0.0 : 3.3;
            B.setup(&s.b,&s.m,&g);
            for(int n=0; n<14000; ++n)
            {
                const double xf = -25.0+2.2*n*s.h;  // the front, 2.2 m/s
                if(n%50==0)
                for(int i=0; i<g.nx; ++i)
                for(int j=0; j<g.ny; ++j)
                {
                    const size_t c = g.id(i,j); const bool w = g.x0+(i+0.5)*g.dx<xf;
                    g.wet[c] = w; g.zs[c] = w ? 0.5 : 0.0; g.u[c] = w ? 2.2 : 0.0;
                }
                s.water(0.0,vec::Zero());
                B.decide(n*s.h,s.h,s.m); s.step();
                if(s.m.mode()==human_motor::RUN) ++ran;
            }
            way[k] = s.b.com(0); falls += s.m.falls();
        }
        check(falls==0 && ran>5000 && way[1]>way[0]+5.0,"a bore comes after it: runs "+num(ran*1.0e-3,"%.1f")+" s, "+num(way[1],"%.1f")+" m in 14 s (walking "+num(way[0],"%.1f")+" m)");
    }

    // the volunteer (1.85 m, about 82 kg with boots and suit) in overtopping waves on a dike crest, Van der Meer et al. (2022): stable up to
    // 1000 l/m, a foot slips up to 2000 l/m, steps back from 2500 l/m on, washed away at 3500 l/m
    {
        struct wave {double V, v, d; int out;};     // out: 0 stays, 1 may go either way, 2 goes
        int wrong = 0; std::string w;
        for(const wave &e : std::vector<wave>{{600,4.6,0.08,0},{1000,4.9,0.12,0},{1500,5.1,0.14,0},{2000,5.3,0.16,1},{2500,5.6,0.17,1},{3500,5.9,0.20,2}})
        {
            sim s(1.85,82.0,false,3.14159265,nullptr,1.5);
            s.b.mu = 0.62;
            const double T = 3.0e-3*e.V/(e.v*e.d);  // velocity and depth fall linearly: the time from the volume
            double x0 = 0.0; bool gone = false;
            for(int n=0; n<14000 && !gone; ++n)
            {
                const double t = n*s.h;
                if(n==5900) x0 = s.b.com(0);
                s.m.brace = t>1.0 ? 1.0 : 0.0; s.m.hwant = 3.14159265;
                for(auto &q : s.b.elem)
                {
                    const double a = t-6.0-(q.xw(0)-x0+0.3)/e.v, z = a>0.0 && a<T ? (1.0-a/T)*std::min(1.0,(a+0.02)/0.1) : 0.0;
                    q.w.wet = z>0.01; q.w.zb = 0.0; q.w.zs = e.d*z; q.w.u = vec(e.v*z,0.0,0.0);
                }
                s.step();
                gone = s.m.falls()>0 || (n>5900 && s.b.com(0)-x0>1.0);
            }
            if((e.out==0 && gone) || (e.out==2 && !gone)) ++wrong;
            w += " "+num(e.V,"%.0f")+(gone ? " goes" : " stays");
        }
        check(wrong==0,"the volunteer in overtopping waves [l/m]:"+w);
    }

    t_measured();
    t_body();
    t_spin();
    t_whole();
    t_ramp();
    t_pushes();
    t_ways();
    t_turn();
    t_about();
    t_kerb();
    t_group();
    t_running();

    // the skins: every edge between two triangles, the volume near that of the body, no point far from the body
    for(int k=0; k<3; ++k)
    {
        const human_skin S(k,k==0 ? 1.6 : 2.4);
        human_body b; b.setup(k==0 ? 1.80 : (k==1 ? 1.66 : 1.28),k==0 ? 79.0 : (k==1 ? 67.0 : 26.0),k==1,0.98,1000.0,9.81,1.1,0.012);
        b.place(0.0,0.0,0.0,0.0); b.q(human_body::KNEE_R) = 1.0; b.q(human_body::HIP_R_P) = 0.8; b.q(human_body::ELB_L) = 1.2; b.kinematics();
        std::vector<float> x(3*S.pt.size()), u(3*S.pt.size());
        S.pose(b,x.data(),u.data());
        std::map<std::pair<int,int>,int> E;
        double V = 0.0, far = 0.0;
        for(const auto &q : S.tri)
        {
            for(int i=0; i<3; ++i) {const int a = q[i], c = q[(i+1)%3]; ++E[std::make_pair(std::min(a,c),std::max(a,c))];}
            const vec p0(x[3*q[0]],x[3*q[0]+1],x[3*q[0]+2]), p1(x[3*q[1]],x[3*q[1]+1],x[3*q[1]+2]), p2(x[3*q[2]],x[3*q[2]+1],x[3*q[2]+2]);
            V += p0.dot(p1.cross(p2))/6.0;
        }
        int open = 0;
        for(const auto &e : E) if(e.second%2) ++open;
        for(size_t i=0; i<S.pt.size(); ++i)
        far = std::max(far,(vec(x[3*i],x[3*i+1],x[3*i+2])-b.com).norm());
        check(open==0 && std::fabs(V*980.0/b.M-1.0)<0.35 && far<0.70*b.H,std::string("skin of a ")+(k==0 ? "man" : k==1 ? "woman" : "child")+": "+std::to_string(S.pt.size())+" points, "+std::to_string(open)+" open edges, volume "+num(1000.0*V,"%.0f")+" l (body "+num(b.M/0.98,"%.0f")+" l)");
    }

    std::printf("\n%d passed, %d failed\n",npass,nfail);
    return nfail>0 ? 1 : 0;
}
