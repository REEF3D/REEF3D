// Standalone check of the cars in the flood (Z 50: src/car_body.cpp, car_driver.cpp, car_skin.cpp): no MPI, no REEF3D solver,
// the water is given.
// Build:  g++ -O2 -std=c++20 -I../../src -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY car_test.cpp \
//         ../../src/car_body.cpp ../../src/car_driver.cpp ../../src/car_skin.cpp ../../src/human_map.cpp \
//         ../../src/human_body.cpp ../../src/human_exit.cpp -o car_test
// Run:    ./car_test
// Checks: a car stands on its wheels with its weight, on a slope too, and slides down one that is steeper than its grip; it
// stops from 10 m/s in the distance of its grip; free flight keeps the momentum; two cars that hit each other keep theirs,
// and none enters the other or a wall; the load of the rear wheels in rising water against the full scale tests of Smith
// et al. (WRL TR 2017/07: Toyota Yaris, Nissan Patrol); model cars float at the depth of the tests of Martinez-Gomariz et
// al. (2018), and begin to slide where theirs did; a car that is hit by the water from the side turns over only when tripped;
// a leaking car floats and sinks; the state from a checkpoint continues bitwise; the driver finds the way round a block, turns
// where the way is closed by water, stops at the water, for a person, and the engine dies in deep water; people in
// the car: the depth up to which a man and a woman open the door against the tests with a real car (Kyoto University), the
// other door beside a wall, out of the window of a car that floats, waiting until the water stands as high inside; the skins are
// closed to the size of the car.
// Architect: Hans Bihs

#include"car_body.h"
#include"car_driver.h"
#include"car_skin.h"
#include"human_exit.h"

#include<cstdio>
#include<cmath>
#include<string>
#include<vector>

typedef car_body::vec vec;
static const double pi = 3.14159265358979;
static int nfail = 0, npass = 0;
static void check(bool ok, const std::string &what)
{
    std::printf("%s  %s\n",ok ? "ok    " : "FAILED",what.c_str());
    if(ok) ++npass; else ++nfail;
}
static std::string num(double v, const char *f = "%.3f") {char b[64]; std::snprintf(b,64,f,v); return b;}

static human_map plain(double slope = 0.0)
{
    human_map m; m.size(200,100); m.x0 = -25.0; m.y0 = -12.5; m.dx = m.dy = 0.25;
    for(bool &o : m.open) o = true;
    for(int j=0; j<m.ny; ++j) for(int i=0; i<m.nx; ++i) m.zg[m.id(i,j)] = slope*(m.x0+(i+0.5)*m.dx);
    return m;
}
static void run(std::vector<car_body*> C, const human_map &m, double T, double dt = 0.02)
{
    const int n = int(std::lround(T/dt));
    for(int k=0; k<n; ++k)
    {
        for(car_body *c : C) c->begin();
        for(int s=0; s<10; ++s) car_body::step(C,m,0.1*dt);
        for(car_body *c : C) c->finish(dt);
    }
}
static double total(const car_body &c) {return c.load[0]+c.load[1]+c.load[2]+c.load[3];}

int main()
{
    const human_map flat = plain();

    // standing
    for(int t=0; t<car_body::NTYPE; ++t)
    {
        car_body c; c.setup(t,0,0,0,0,0,false,1000.0,9.81);
        c.place(0.0,0.0,0.7,flat);
        run({&c},flat,3.0);
        const vec x = c.world(vec::Zero());
        check(std::fabs(total(c)/(c.M*9.81)-1.0)<1.0e-3 && std::fabs(x(2))<0.01 && x.head<2>().norm()<0.01 && c.v.norm()<1.0e-3,
              std::string("a ")+car_body::name(t)+" stands on its wheels: "+num(total(c)/1000.0,"%.2f")+" kN, off by "+num(1000.0*std::fabs(x(2)),"%.1f")+" mm");
    }
    {
        const human_map m = plain(0.20), n = plain(0.60);
        car_body c; c.setup(car_body::SMALL,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,pi/2.0,m); run({&c},m,4.0);
        car_body d; d.setup(car_body::SMALL,0,0,0,0,0,false,1000.0,9.81); d.place(15.0,0.0,0.0,n); run({&d},n,1.0); const double v1 = d.v.norm(); run({&d},n,1.0);
        const double a = 9.81*(std::sin(std::atan(0.6))-0.5*std::cos(std::atan(0.6)));
        check(c.world(vec::Zero()).head<2>().norm()<0.03 && std::fabs((d.v.norm()-v1)/a-1.0)<0.05,"parked across a slope of 1 : 5 it stays, on 1 : 1.7 it slides with "+num(d.v.norm()-v1,"%.2f")+" m/s2 ("+num(a,"%.2f")+")");
    }
    {
        car_body c; c.setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c.place(-15.0,0.0,0.0,flat); run({&c},flat,1.0);
        const double x0 = c.com(0); c.v(0) = 10.0; run({&c},flat,4.0);
        const double s = 100.0/(2.0*0.5*9.81);
        check(std::fabs((c.com(0)-x0)/s-1.0)<0.06 && c.v.norm()<1.0e-3,"with locked wheels it stops from 10 m/s after "+num(c.com(0)-x0,"%.2f")+" m ("+num(s,"%.2f")+")");
    }
    {
        car_body c; c.setup(car_body::SUV,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat);
        c.com(2) += 60.0; c.v = vec(3.0,-1.0,2.0); c.om = vec(1.0,2.0,-1.0);
        auto L = [&]() {const Eigen::Matrix3d I = c.R*vec(c.M*0.137*c.B*c.B,c.M*0.068*c.L*c.L,c.M*0.073*c.L*c.L).asDiagonal()*c.R.transpose(); return vec(I*c.om);};
        const vec l0 = L(); run({&c},flat,1.0); const vec l1 = L();
        check(std::fabs(c.v(0)-3.0)<1.0e-9 && std::fabs(c.v(2)-(2.0-9.81))<1.0e-6 && (l1-l0).norm()<0.02*l0.norm(),"thrown, it keeps its momentum, and its angular momentum within "+num(100.0*(l1-l0).norm()/l0.norm(),"%.2f")+" %");
    }
    // two cars, and a wall
    {
        car_body a, b;
        a.setup(car_body::SMALL,0,0,0,0,0,false,1000.0,9.81); b.setup(car_body::SUV,0,0,0,0,0,false,1000.0,9.81);
        a.place(-5.0,0.3,0.0,flat); b.place(0.0,0.0,1.3,flat); a.mu = b.mu = 0.0; run({&a,&b},flat,1.0);
        a.v(0) = 4.0; const double p0 = a.M*4.0; double deep = 0.0;
        for(int k=0; k<40; ++k)
        {
            run({&a,&b},flat,0.05);
            for(double u=-0.5; u<0.51; u+=0.25) for(double w : {-0.5,0.5})
            {double d; vec n; bool r; if(b.near(b.local(a.world(vec(u*a.L,w*a.B,0.5))),0.0,d,n,r)) deep = std::max(deep,-d);}
        }
        const double p1 = a.M*a.v(0)+b.M*b.v(0);
        check(std::fabs(p1/p0-1.0)<0.02 && deep<0.06 && b.v(0)>0.5,"one car runs into another: the momentum stays ("+num(p1/p0)+"), "+num(100.0*deep,"%.1f")+" cm deep, the other goes with "+num(b.v(0),"%.2f")+" m/s");
    }
    {
        human_map m = plain();
        for(int j=0; j<m.ny; ++j) for(int i=0; i<m.nx; ++i) {const double x = m.x0+(i+0.5)*m.dx, y = m.y0+(j+0.5)*m.dy; if(x>5.0 && x<6.0 && std::fabs(y)>1.6) m.zg[m.id(i,j)] = 4.0;}
        car_body c; c.setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.2,1.35,m); c.mu = 0.05; run({&c},m,0.5);
        double deep = 0.0;
        for(int k=0; k<200; ++k)
        {
            c.Fp = vec(4000.0,0.0,0.0); c.Tp.setZero(); run({&c},m,0.05);
            for(double y : {-1.5,1.5}) for(double x : {5.0,6.0}) {vec l = c.local(vec(x,y,0.4)); double d; vec n; bool r; if(c.near(l,0.0,d,n,r)) deep = std::max(deep,-d);}
        }
        check(deep<0.10 && c.com(0)>2.5,"pushed against a gap that is too narrow it jams, the corners "+num(100.0*deep,"%.1f")+" cm in its side");
    }
    {
        human_map m = plain();
        for(int j=0; j<m.ny; ++j) for(int i=0; i<m.nx; ++i) if(m.x0+(i+0.5)*m.dx>5.0) m.zg[m.id(i,j)] = 1.2;
        car_body c; c.setup(car_body::SUV,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,m); c.v = vec(1.0,0.0,0.0);
        c.w.wet = true; c.w.z0 = 0.65; c.w.u = vec(2.5,-0.1,0.0);
        double in = -9.0, up = 0.0;
        for(int k=0; k<100; ++k) {run({&c},m,0.1); in = std::max(in,c.world(vec(0.5*c.L,0.0,0.9*c.waist))(0)-5.0); up = std::max(up,c.world(vec::Zero())(2));}
        check(in>-0.05 && in<0.05 && up<0.25,"driven against a terrace of 1.2 m it stays before it: "+num(100.0*in,"%.1f")+" cm in it, lifted by "+num(up,"%.2f")+" m");
    }
    // the load of the wheels in rising water
    {
        struct test {const char *n; int t; double L, B, H, M, gc, share; std::vector<double> h, r; double tol, off;};
        for(const test &q : std::vector<test>{{"Yaris",car_body::SMALL,4.30,1.69,1.50,1045.0,0.155,0.55,{0.0,0.10,0.20,0.40,0.49},{4.6,4.5,4.5,2.79,1.37},0.60,0.585},
                                              {"Patrol",car_body::SUV,4.97,1.84,1.85,2478.0,0.50,0.61,{0.0,0.265,0.40,0.61,0.73,0.84,0.92},{9.45,9.34,8.54,5.96,4.46,3.28,2.14},1.50,0.97}})
        {
            car_body c; c.share = q.share; c.setup(q.t,q.L,q.B,q.H,q.M,q.gc,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat); run({&c},flat,2.0);
            double h = 0.0, worst = 0.0, off = 0.0; size_t n = 0; std::string s;
            c.w.wet = true;
            while(h<1.1 && off==0.0)
            {
                const double rear = (c.load[2]+c.load[3])/1000.0;
                if(n<q.h.size() && h>=q.h[n]-1.0e-6) {worst = std::max(worst,std::fabs(rear-q.r[n])); s += num(rear," %.1f")+num(q.r[n],"(%.1f)"); ++n;}
                if(rear<0.02) off = h;
                h += 0.0014; c.w.z0 = h; run({&c},flat,0.5,0.05);
            }
            check(worst<q.tol && std::fabs(off-q.off)<0.06,std::string("rear wheels of the ")+q.n+" in rising water, measured in brackets [kN]:"+s+"; off the ground at "+num(off,"%.2f")+num(q.off," (%.2f m)"));
        }
    }
    // model cars: tight boxes
    {
        struct test {const char *n; int t; double L, B, H, M, gc, mu, hb, vy;};
        for(const test &q : std::vector<test>{{"Mini",car_body::SMALL,3.67,1.68,1.41,1169.0,0.140,0.55,0.395,0.49},{"Audi Q7",car_body::SUV,5.18,1.89,1.74,2409.0,0.252,0.59,0.511,0.89}})
        {
            auto moves = [&](double y, double v, double head)
            {
                car_body c; c.setup(q.t,q.L,q.B,q.H,q.M,q.gc,true,1000.0,9.81); c.mu = q.mu; c.place(0.0,0.0,head,flat);
                c.w.wet = true; c.w.z0 = y; run({&c},flat,2.0);
                if(v==0.0) return total(c)<20.0;
                const double x0 = c.com(0); c.w.u = vec(v,0.0,0.0); run({&c},flat,2.0);
                return c.com(0)-x0>0.05;
            };
            auto limit = [&](double a, double b, auto f) {for(int k=0; k<8; ++k) {const double m = 0.5*(a+b); if(f(m)) b = m; else a = m;} return b;};
            const double hb = limit(0.2,0.9,[&](double y) {return moves(y,0.0,0.0);});
            const double y = 0.55*q.hb, a = y*limit(0.0,8.0,[&](double v) {return moves(y,v,pi/2.0);}), b = y*limit(0.0,8.0,[&](double v) {return moves(y,v,0.0);});
            check(std::fabs(hb/q.hb-1.0)<0.08 && a<1.6*q.vy && b>0.8*q.vy,std::string("model of a ")+q.n+": floats at "+num(hb)+num(q.hb," (%.3f) m, slides at depth x velocity ")+num(a,"%.2f")+" from the side, "+num(b,"%.2f")+" from the front"+num(q.vy," (%.2f m2/s)"));
        }
    }
    // floats, and sinks as it fills
    {
        car_body c; c.setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat); run({&c},flat,1.0);
        c.w.wet = true; c.w.z0 = 1.2; double t = 0.0, top = 0.0, down = 0.0;
        while(t<600.0 && down==0.0) {run({&c},flat,1.0); t += 1.0; const double z = c.world(vec::Zero())(2); top = std::max(top,z); if(top>0.3 && z<0.25*top) down = t;}
        check(top>0.4 && down>40.0 && down<400.0,"in 1.2 m of water it lifts off by "+num(top,"%.2f")+" m and is on the ground again after "+num(down,"%.0f")+" s");
    }
    // a checkpoint
    {
        car_body a, b; for(car_body *c : {&a,&b}) {c->setup(car_body::VAN,0,0,0,0,0,false,1000.0,9.81); c->place(0.0,0.0,0.4,flat);}
        a.w.wet = true; a.w.z0 = 0.55; a.w.u = vec(1.5,0.3,0.0); run({&a},flat,3.0);
        std::vector<double> s; a.pack(s); const double *q = s.data(); b.unpack(q); b.place(0,0,0.4,flat); q = s.data(); b.unpack(q);
        run({&a},flat,3.0); run({&b},flat,3.0);
        check(q==s.data()+s.size() && a.com==b.com && a.quat.coeffs()==b.quat.coeffs() && a.v==b.v,"the state from a checkpoint continues bitwise");
    }
    // the driver
    auto drive = [&](const human_map &m, car_body &c, car_driver &d, double T)
    {
        for(int k=0; k<int(T/0.02); ++k) {d.decide(0.02*k); run({&c},m,0.02); if(d.act()==car_driver::THERE && c.v.norm()<0.02) return 0.02*k;}
        return -1.0;
    };
    auto town = [&]()
    {
        human_map m = plain(); m.x0 = m.y0 = 0.0; for(bool &o : m.open) o = false;
        for(int j=0; j<m.ny; ++j) for(int i=0; i<m.nx; ++i) {const double x = (i+0.5)*m.dx, y = (j+0.5)*m.dy; if(x>15.0 && x<35.0 && y>8.0 && y<17.0) m.zg[m.id(i,j)] = 5.0;}
        return m;
    };
    {
        const human_map m = town();
        for(int k=0; k<3; ++k)
        {
            car_body c; c.setup(k,0,0,0,0,0,false,1000.0,9.81); c.place(5.0,4.0,k*pi/2.0,m);
            car_driver d; d.goal = car_driver::vec2(44.0,21.0); d.setup(&c,&m);
            const double t = drive(m,c,d,60.0);
            check(t>0.0 && t<45.0 && c.bump<1.0,"the driver finds the way round the block, start at "+num(90.0*k,"%.0f")+" deg: "+num(t,"%.0f")+" s");
        }
        human_map w = m;
        for(int j=0; j<m.ny; ++j) for(int i=0; i<m.nx; ++i) if((i+0.5)*m.dx>25.0 && (j+0.5)*m.dy<8.0) {const size_t q = m.id(i,j); w.wet[q] = 1; w.zs[q] = 0.5;}
        car_body c; c.setup(0,0,0,0,0,0,false,1000.0,9.81); c.place(5.0,4.0,0.0,w);
        car_driver d; d.goal = car_driver::vec2(44.0,21.0); d.setup(&c,&w);
        const double t = drive(w,c,d,80.0);
        check(t>0.0 && c.com(1)>17.0,"with 0.5 m of water in one street he takes the other: "+num(t,"%.0f")+" s");
    }
    {
        human_map m = plain();
        for(size_t c=0; c<m.zg.size(); ++c) {const double x = m.x0+(double(c%m.nx)+0.5)*m.dx; if(x>5.0) {m.zg[c] = -std::min(1.0,0.125*(x-5.0)); m.wet[c] = 1; m.zs[c] = 0.0;}}
        car_body a, b; for(car_body *c : {&a,&b}) {c->setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c->place(-18.0,0.0,0.0,m);}
        car_driver d, e; for(car_driver *q : {&d,&e}) q->goal = car_driver::vec2(23.0,0.0);
        e.dare = 3.0; d.setup(&a,&m); e.setup(&b,&m);
        drive(m,a,d,15.0); drive(m,b,e,15.0);
        const double xa = a.world(vec(0.5*a.L,0.0,0.0))(0), xb = b.world(vec(0.5*b.L,0.0,0.0))(0);
        check(d.act()==car_driver::WATER && xa<7.5 && xa>3.0 && a.v.norm()<0.02,"the careful one stops at the edge of the water, the front in "+num(0.125*(xa-5.0),"%.2f")+" m");
        check(e.act()==car_driver::STALLED && xb>8.0 && b.v.norm()<0.02,"the engine of the bold one dies in "+num(0.125*(xb-5.0),"%.2f")+" m of water");
    }
    {
        car_body c; c.setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c.place(-18.0,0.0,0.0,flat);
        car_driver d; d.goal = car_driver::vec2(20.0,0.0); d.setup(&c,&flat); d.people.push_back(car_driver::vec2(5.0,0.4));
        drive(flat,c,d,15.0);
        const double gap = 5.0-c.world(vec(0.5*c.L,0.0,0.0))(0);
        check(gap>0.3 && gap<3.0 && c.v.norm()<0.1,"he stops for a person, "+num(gap,"%.2f")+" m before");
    }
    // people in the car
    {
        struct ride {human_body b; human_exit e;};
        auto seat = [&](ride &r, car_body &c, bool woman, int k)
        {
            r.b.setup(woman ? 1.66 : 1.80,woman ? 62.0 : 80.0,woman,0.98,1000.0,9.81,1.5,0.012); r.b.place(0.0,0.0,0.0,0.0);
            r.e.stand = r.b.pos(2); r.e.stage = human_exit::SEATED; r.e.car = 0; r.e.seat = k; r.e.push = woman ? 370.0 : 600.0; r.e.react = 1.0;
            c.seat[k] = r.b.M;
        };
        // the car stands in water at rest, h deep; how they get out, and when
        auto leave = [&](const human_map &m, car_body &c, std::vector<ride*> R, double h, double T, bool floats, std::vector<int> &log)
        {
            c.w.wet = true; double t = 0.0, last = -1.0;
            const double u0 = m.ground(c.com(0),c.com(1));
            for(int k=0; k<int(T/0.02); ++k, t+=0.02)
            {
                c.w.z0 = u0+std::min(h,0.5*t);
                if(floats) run({&c},m,0.02); else {c.begin(); const vec x = c.com; const Eigen::Quaterniond q = c.quat; for(int s=0; s<2; ++s) {std::vector<car_body*> one{&c}; car_body::step(one,m,0.01); c.com = x; c.quat = q; c.R = q.toRotationMatrix(); c.v.setZero(); c.om.setZero();} c.finish(0.02);}
                bool busy[8] = {false,false,false,false,false,false,false,false};
                for(ride *r : R) if(r->e.inside() && r->e.stage!=human_exit::SEATED) busy[r->e.way()] = true;
                bool all = true;
                for(ride *r : R)
                {
                    r->e.afloat = floats && c.w.z0>0.9;
                    const int ev = r->e.step(t,0.02,t>1.0,c,m,{},busy);
                    if(ev==human_exit::SHUT || ev==human_exit::OPENS || ev==human_exit::THROUGH) log.push_back(ev*10+r->e.way());
                    if(ev==human_exit::OUT) last = t;
                    if(r->e.inside()) {r->e.pose(r->b,c,m,t); all = false;}
                }
                if(all) return last;
            }
            return -1.0;
        };
        // (sedan: the edge of the door is 0.25 m above the road)
        double lim[2];
        for(int f=0; f<2; ++f)
        {
            double a = 0.3, b = 1.2;
            for(int n=0; n<9; ++n)
            {
                const double h = 0.5*(a+b);
                car_body c; c.setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat); c.w.wet = true; c.w.z0 = h;
                (human_exit::force(c,1)<(f ? 370.0 : 600.0) ? a : b) = h;
            }
            lim[f] = a;
        }
        check(lim[0]>0.65 && lim[0]<0.80 && lim[1]>0.55 && lim[1]<0.75,"the front door opens up to "+num(lim[0],"%.2f")+" m of water for a man, "+num(lim[1],"%.2f")+" m for a woman (tests with a real car: 0.7 to 0.8 m)");
        {
            car_body c; c.setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat);
            ride a, b; seat(a,c,false,1); seat(b,c,true,0); std::vector<int> log;
            const double t = leave(flat,c,{&a,&b},0.45,60.0,false,log);
            check(t>3.0 && t<16.0 && log.size()==2 && log[0]/10==human_exit::OPENS && c.door[1]>0.9 && c.door[0]>0.9 && c.seat[0]+c.seat[1]==0.0,"two in 0.45 m of water are out through their doors after "+num(t,"%.0f")+" s");
            const vec p = c.local(a.b.pos);
            check(p(1)>0.5*c.B+0.2 && std::fabs(a.b.pos(2)-a.e.stand)<0.05,"the driver stands "+num(p(1)-0.5*c.B,"%.2f")+" m beside the car");
        }
        {
            human_map m = plain();
            for(int j=0; j<m.ny; ++j) for(int i=0; i<m.nx; ++i) if(m.y0+(j+0.5)*m.dy>1.1) m.zg[m.id(i,j)] = 3.0;
            car_body c; c.setup(car_body::SMALL,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,m);
            ride a; seat(a,c,false,1); std::vector<int> log;
            const double t = leave(m,c,{&a},0.3,60.0,false,log);
            check(t>0.0 && log.size()==1 && log[0]==human_exit::OPENS*10,"beside a wall the driver takes the other door: "+num(t,"%.0f")+" s");
        }
        {
            car_body c; c.setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat);
            ride a, b, d; seat(a,c,false,1); seat(b,c,true,0); seat(d,c,true,3); std::vector<int> log;
            const double t = leave(flat,c,{&a,&b,&d},1.5,120.0,true,log);
            int win = 0; for(int e : log) if(e/10==human_exit::THROUGH) ++win;
            check(t>0.0 && t<60.0 && win==3 && log.size()==3,"three are out of a car that floats in 1.5 m of water, "+std::to_string(win)+" through the windows, after "+num(t,"%.0f")+" s (tests with people: four in 53 s through one window)");
        }
        {
            car_body c; c.setup(car_body::SMALL,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat);
            ride a; seat(a,c,true,1); a.e.react = 6.0; std::vector<int> log;
            const double t = leave(flat,c,{&a},1.10,900.0,false,log);
            check(log.size()==2 && log[0]/10==human_exit::SHUT && log[1]/10==human_exit::OPENS && t>30.0,"in 1.10 m, over the edge of the window, the door is held shut; it gives way after "+num(t,"%.0f")+" s, with "+num(c.cabin(),"%.2f")+" m in the car");
        }
        {
            car_body c, d; for(car_body *q : {&c,&d}) {q->setup(car_body::SEDAN,0,0,0,0,0,false,1000.0,9.81); q->place(0.0,0.0,0.0,flat);}
            ride a, b; seat(a,c,false,1); seat(b,d,false,1); std::vector<int> l1;
            leave(flat,c,{&a},0.45,7.0,false,l1);
            std::vector<double> s; c.pack(s); a.e.pack(s); const double *q = s.data(); d.unpack(q); b.e.unpack(q);
            bool y1[8] = {}, y2[8] = {}; bool same = q==s.data()+s.size();
            for(double t=7.0; t<16.0; t+=0.02) {const int e1 = a.e.step(t,0.02,true,c,flat,{},y1), e2 = b.e.step(t,0.02,true,d,flat,{},y2); if(a.e.inside()) {a.e.pose(a.b,c,flat,t); b.e.pose(b.b,d,flat,t);} same = same && e1==e2 && a.b.pos==b.b.pos;}
            check(same && !a.e.inside(),"the way out from a checkpoint continues bitwise");
        }
    }
    // the skins
    for(int t=0; t<car_body::NTYPE; ++t)
    {
        car_body c; c.setup(t,0,0,0,0,0,false,1000.0,9.81); c.place(0.0,0.0,0.0,flat);
        car_skin s(c); std::vector<float> x(3*s.pt.size()), u(x.size()); s.pose(c,x.data(),u.data());
        float lo[3] = {9,9,9}, hi[3] = {-9,-9,-9}; double V = 0.0;
        for(size_t n=0; n<s.pt.size(); ++n) for(int k=0; k<3; ++k) {lo[k] = std::min(lo[k],x[3*n+k]); hi[k] = std::max(hi[k],x[3*n+k]);}
        for(const auto &q : s.tri) if(s.pt[q[0]].wheel<0) {vec p[3]; for(int k=0; k<3; ++k) p[k] = vec(x[3*q[k]],x[3*q[k]+1],x[3*q[k]+2]); V += p[0].dot(p[1].cross(p[2]))/6.0;}
        check(std::fabs(hi[0]-lo[0]-c.L)<0.12 && std::fabs(hi[1]-lo[1]-c.B)<0.05 && std::fabs(hi[2]-c.H)<0.05 && std::fabs(lo[2])<0.02 && V>0.45*c.L*c.B*c.H && V<0.95*c.L*c.B*c.H,
              std::string("the skin of the ")+car_body::name(t)+": "+num(hi[0]-lo[0],"%.2f")+" x "+num(hi[1]-lo[1],"%.2f")+" x "+num(hi[2],"%.2f")+" m, "+num(V,"%.1f")+" m3");
    }

    std::printf("%d ok, %d failed\n",npass,nfail);
    return nfail>0 ? 1 : 0;
}
