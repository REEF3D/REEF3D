/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"human_coupling.h"
#include"lexer.h"
#include"ghostcell.h"
#include<mpi.h>
#include<cmath>
#include<random>
#include<fstream>
#include<sstream>
#include<iostream>
#include<iomanip>
#include<algorithm>
#include"output_folder.h"
#include"reefckpt.h"

//  human.dat, one keyword per line, "#" starts a comment:
//
//   person <name> x y heading [options]        a person at x, y, looking along heading [deg]
//   person <name> in <car> [options]           a person in that car (named before): the first one in the driver's seat, then the one beside, two behind
//   group <name> n x1 x2 y1 y2 [options]       n persons at random places in the box, heights and masses of a population
//      options: male | female  child | elderly  height <m>  mass <kg>  speed <m/s>  run <m/s> (3.3 men, 3.0 women, 2.7 children)  react <s>  hv <m2/s>  power <W> (75 men, 40 women)  sight <m>
//               strength <1 = trained adult>  density <1000 kg/m3>
//               task evacuate | stand | free | walk <deg>
//   car <name> x y heading [options]           a car at x, y (its middle), standing with the wheels locked
//   parking <name> n x1 y1 x2 y2 [options]     n cars in a row from x1, y1 to x2, y2, one behind the other, of all sorts
//      a car that drives: drive x y  speed <m/s, 8>  dare <the depth the driver goes into, 0.25 m>  stall <the depth that ends the engine, 0.45 m>  start <s>
//      options: small | sedan | suv | van  length <m>  width <m>  height <m>  mass <kg>  clearance <m>  friction <tyres, 0.5>
//               leak <m2> (0.008, the gaps where the water comes in)  sealed (one tight box, as a model car)  drag <cd> (1.3, only without the reaction)
//   refuge x y r                               a place to reach
//   warning t                                  a warning at t: everybody starts a reaction time later (or after seeing the flood)
//   friction mu [mudry]                        soles on the ground, in the water and on dry ground (0.5 0.7)
//   drag cd ct                                 clothed: 1.5 0.012; bare skin: 1.1 0.012
//   print dt                                   the bodies as VTP every dt (0.1 s; 0: off)
//   log dt                                     the logs every dt (0.05 s)
//   reaction 0 | 1                             the force of the people on the water (1)
//   seed n                                     for the groups

human_coupling::human_coupling(lexer *p, ghostcell *pgc)
{
    rho = p->W1;
    grav = std::fabs(p->W22);
    oneway = p->A510>=11;       // the semi-implicit step has no stages with a forcing: the water acts on the people only
    read(p,pgc);
}

human_coupling::~human_coupling()
{
}

double human_coupling::kernel(double r) const
{
    r = std::fabs(r);
    return r<2.0 ? 0.25*(1.0 + std::cos(0.5*PI*r)) : 0.0;
}

void human_coupling::read(lexer *p, ghostcell *pgc)
{
    std::string content;
    int len = 0;

    if(p->mpirank==0)
    {
        std::ifstream f("human.dat");
        if(!f) len = -1;
        else
        {
            std::stringstream ss;
            ss<<f.rdbuf();
            content = ss.str();
            len = int(content.size());
        }
    }
    MPI_Bcast(&len,1,MPI_INT,0,pgc->mpi_comm);

    auto stop = [&](const std::string &s)
    {
        if(p->mpirank==0)
        std::cout<<"\n!!! Z 50: "<<s<<" !!!\n"<<std::endl;
        pgc->final(true);
        exit(1);
    };

    // the ground map and the positions are those of a Cartesian grid (stretched is fine)
    if(p->geo_curv==1 || p->geo_mb>0) stop("people need a Cartesian grid of one block (no G 50 curvilinear or multi-block grid)");
    if(len<0) stop("human.dat not found in the case directory");
    content.resize(len);
    if(len>0) MPI_Bcast(&content[0],len,MPI_CHAR,0,pgc->mpi_comm);

    struct options {double H = 0.0, M = 0.0; int female = -1; double speed = 0.0, run = 0.0, react = 2.0, hv = 0.0, power = 0.0, sight = 40.0, strength = 0.0, dens = 0.98, wdir = 0.0; int task = human_brain::EVACUATE; bool child = false, old = false;};
    struct entry {std::string name; double x, y, head; options o; int car = -1, seat = 0;};
    std::vector<entry> E;
    double twarn = 1.0e20;
    unsigned seed = 1;
    std::mt19937 rng(seed);

    std::istringstream in(content);
    std::string line;
    int nl = 0;
    while(std::getline(in,line))
    {
        ++nl;
        const size_t h = line.find('#');
        if(h!=std::string::npos) line.resize(h);
        std::istringstream ss(line);
        std::string key;
        if(!(ss>>key)) continue;

        auto bad = [&]() {stop("human.dat, line " + std::to_string(nl) + ": " + line);};

        auto opts = [&](options &o)
        {
            std::string k;
            while(ss>>k)
            {
                if(k=="female") o.female = 1;
                else if(k=="child") o.child = true;
                else if(k=="elderly") o.old = true;
                else if(k=="male") o.female = 0;
                else if(k=="task")
                {
                    std::string t; ss>>t;
                    if(t=="evacuate") o.task = human_brain::EVACUATE;
                    else if(t=="stand") o.task = human_brain::STAND;
                    else if(t=="free") o.task = human_brain::FREE;
                    else if(t=="walk") {o.task = human_brain::WALK; if(!(ss>>o.wdir)) bad();}
                    else bad();
                }
                else
                {
                    double v;
                    if(!(ss>>v)) bad();
                    if(k=="height") o.H = v; else if(k=="mass") o.M = v; else if(k=="speed") o.speed = v;
                    else if(k=="run") o.run = v;
                    else if(k=="react") o.react = v; else if(k=="hv") o.hv = v; else if(k=="power") o.power = v;
                    else if(k=="sight") o.sight = v; else if(k=="strength") o.strength = v; else if(k=="density") o.dens = v;
                    else bad();
                }
            }
        };

        if(key=="person")
        {
            entry e;
            if(!(ss>>e.name)) bad();
            std::string w;
            const auto at = ss.tellg();
            if(ss>>w && w=="in")
            {
                if(!(ss>>w)) bad();
                for(size_t c=0; c<C.size(); ++c) if(C[c]->name==w) e.car = int(c);
                if(e.car<0) stop("human.dat, line " + std::to_string(nl) + ": no car " + w + " before this line");
                static const int order[4] = {1,0,3,2};
                int n = 0;
                for(const entry &q : E) if(q.car==e.car) ++n;
                if(n>=(C[e.car]->body.type==car_body::VAN ? 2 : 4)) stop("human.dat, line " + std::to_string(nl) + ": the car " + w + " is full");
                e.seat = order[n];
                e.x = C[e.car]->x; e.y = C[e.car]->y; e.head = C[e.car]->heading*180.0/PI;
            }
            else
            {
                ss.clear(); ss.seekg(at);
                if(!(ss>>e.x>>e.y>>e.head)) bad();
            }
            opts(e.o);
            E.push_back(e);
        }
        else if(key=="group")
        {
            std::string name; int n; double b[4];
            if(!(ss>>name>>n>>b[0]>>b[1]>>b[2]>>b[3])) bad();
            options o;
            opts(o);
            // (own transforms of the generator: the same people with every compiler)
            auto uni = [&]() {return (double(rng())+0.5)/4294967296.0;};
            auto gauss = [&]() {const double a = uni(), c = uni(); return std::sqrt(-2.0*std::log(a))*std::cos(2.0*PI*c);};
            for(int i=0; i<n; ++i)
            {
                entry e;
                e.name = name + std::to_string(i+1);
                e.o = o;
                bool free = false;
                for(int tr=0; tr<200 && !free; ++tr)
                {
                    e.x = b[0]+uni()*(b[1]-b[0]);
                    e.y = b[2]+uni()*(b[3]-b[2]);
                    free = true;
                    for(const entry &q : E) if(q.car<0 && std::hypot(q.x-e.x,q.y-e.y)<0.8) free = false;
                    for(const auto &c : C)
                    {
                        const double cs = std::cos(c->heading), sn = std::sin(c->heading), rx = e.x-c->x, ry = e.y-c->y;
                        if(std::fabs(cs*rx+sn*ry)<0.5*c->body.L+0.4 && std::fabs(-sn*rx+cs*ry)<0.5*c->body.B+0.4) free = false;
                    }
                }
                e.head = 360.0*uni();
                const int f = o.female>=0 ? o.female : (uni()<0.5 ? 1 : 0);
                e.o.female = f;
                const double ra = std::max(-2.0,std::min(2.0,gauss())), rb = std::max(-2.0,std::min(2.0,gauss())), rc = std::max(-2.0,std::min(2.0,gauss()));
                if(o.H<=0.0) e.o.H = o.child ? 1.28+0.08*ra : (f ? 1.66+0.065*ra : 1.80+0.070*ra);
                if(o.M<=0.0) e.o.M = (o.child ? 16.0+1.2*rb : 24.5+3.0*rb)*e.o.H*e.o.H;
                e.o.speed = (o.speed>0.0 ? o.speed : (o.old ? 1.1 : 1.4))*(1.0+0.10*rc);
                e.o.react = o.react*(0.6+0.8*uni());
                E.push_back(e);
            }
        }
        else if(key=="car" || key=="parking")
        {
            std::string name; double b[4]; int n = 1;
            if(!(ss>>name)) bad();
            if(key=="car") {if(!(ss>>b[0]>>b[1]>>b[2])) bad();}
            else if(!(ss>>n>>b[0]>>b[1]>>b[2]>>b[3])) bad();
            bool drive = false; double w0[6] = {0.0,0.0,8.0,0.25,0.45,0.0};
            int type = -1; double q[9] = {0.0,0.0,0.0,0.0,0.0,0.5,0.008,1.3,0.0}; bool sealed = false;
            std::string k;
            while(ss>>k)
            {
                bool t = false;
                for(int i=0; i<car_body::NTYPE; ++i) if(k==car_body::name(i)) {type = i; t = true;}
                if(t) continue;
                if(k=="sealed") {sealed = true; continue;}
                if(k=="drive" && key=="car") {if(!(ss>>w0[0]>>w0[1])) bad(); drive = true; continue;}
                if(k=="speed" || k=="dare" || k=="stall" || k=="start") {if(!(ss>>w0[k=="speed" ? 2 : (k=="dare" ? 3 : (k=="stall" ? 4 : 5))])) bad(); continue;}
                static const char *w[] = {"length","width","height","mass","clearance","friction","leak","drag"};
                int i = 0;
                while(i<8 && k!=w[i]) ++i;
                if(i==8 || !(ss>>q[i])) bad();
            }
            for(int i=0; i<n; ++i)
            {
                std::unique_ptr<vehicle> c(new vehicle);
                c->name = key=="car" ? name : name + std::to_string(i+1);
                const double s = n>1 ? double(i)/(n-1) : 0.0;
                c->x = key=="car" ? b[0] : b[0]+s*(b[2]-b[0]);
                c->y = key=="car" ? b[1] : b[1]+s*(b[3]-b[1]);
                c->heading = key=="car" ? b[2]*PI/180.0 : std::atan2(b[3]-b[1],b[2]-b[0]);
                static const int mix[7] = {0,1,0,2,1,0,3};
                c->body.setup(type>=0 ? type : (key=="car" ? int(car_body::SEDAN) : mix[(C.size())%7]),q[0],q[1],q[2],q[3],q[4],sealed,rho,grav);
                c->body.mu = q[5]; c->body.leak = q[6]; c->body.cd = q[7];
                if(drive)
                {
                    c->driver = std::make_unique<car_driver>();
                    c->driver->goal = car_driver::vec2(w0[0],w0[1]);
                    c->driver->speed = w0[2]; c->driver->dare = w0[3]; c->driver->stall = w0[4]; c->driver->start = w0[5];
                }
                C.push_back(std::move(c));
            }
        }
        else if(key=="refuge")
        {
            human_brain::refuge r;
            if(!(ss>>r.x>>r.y>>r.r)) bad();
            refuges.push_back(r);
        }
        else if(key=="warning") {if(!(ss>>twarn)) bad();}
        else if(key=="friction") {if(!(ss>>mu)) bad(); if(!(ss>>mudry)) mudry = std::max(mu,0.7);}
        else if(key=="drag") {if(!(ss>>cd>>ct)) bad();}
        else if(key=="print") {if(!(ss>>dtprint)) bad();}
        else if(key=="log") {if(!(ss>>dtlog)) bad();}
        else if(key=="reaction") {int r; if(!(ss>>r)) bad(); reaction = r!=0;}
        else if(key=="seed") {if(!(ss>>seed)) bad(); rng.seed(seed);}
        else bad();
    }

    if(E.empty() && C.empty()) stop("no person and no car in human.dat");
    if(!C.empty() && p->j_dir==0) stop("cars need a 3D grid");

    for(size_t n=0; n<E.size(); ++n)
    {
        entry &e = E[n];
        options &o = e.o;
        if(o.female<0) o.female = 0;
        // (a child of 8 years; an elderly person has two thirds of the strength, walks slower and does not run)
        if(o.H<=0.0) o.H = o.child ? 1.28 : (o.female ? 1.66 : 1.80);
        if(o.M<=0.0) o.M = (o.child ? 16.0 : 24.5)*o.H*o.H;
        if(o.strength<=0.0) o.strength = o.old ? 0.67 : 1.0;
        if(o.speed<=0.0) o.speed = o.old ? 1.1 : 1.4*std::sqrt(std::min(1.0,o.H/1.66));
        if(o.run<=0.0) o.run = o.old ? 0.0 : (o.child ? 2.7 : (o.female==1 ? 3.0 : 3.3));
        std::unique_ptr<person> q(new person);
        q->name = e.name;
        q->x = e.x; q->y = e.y; q->heading = e.head*PI/180.0;
        q->owner = int(n)%p->mpi_size;
        q->female = o.female==1;
        q->body.setup(o.H,o.M,o.female==1,o.dens,rho,grav,cd,ct);
        for(human_body::joint &j : q->body.jnt) {j.tmax_p *= o.strength; j.tmax_n *= o.strength;}
        q->motor.fit = o.strength;
        q->body.mu = mu;
        q->body.mudry = mudry;
        q->brain.task = o.task;
        q->brain.speed = o.speed;
        q->brain.srun = o.run;
        q->brain.react = o.react;
        q->brain.warned = twarn;
        q->brain.sight = o.sight;
        // what a person keeps up against the water while wading: from the speeds of 188 people in 0.35, 0.6 and 0.9 m of water
        // (Acta Polytechnica, CTU, article 11596; men 1.05, 1.00, 0.84 m/s, women 0.91, 0.80, 0.68 m/s): 0.5 rho Cd A v^3 is
        // 60-90 W for the men and 35-42 W for the women at all three depths
        q->brain.Pmax = (o.power>0.0 ? o.power : (o.child ? 1.0*o.M : (o.female==1 ? 40.0 : 75.0)))*o.strength;
        q->brain.hvmax = o.hv>0.0 ? o.hv : 0.0045*o.H*o.M;
        q->brain.wdir = o.wdir*PI/180.0;
        q->brain.refuges = refuges;
        q->hvmax = 0.0;
        if(e.car>=0)
        {
            q->exit.stage = human_exit::SEATED; q->exit.car = e.car; q->exit.seat = e.seat;
            q->exit.push = (o.child ? 0.35 : (o.female==1 ? 370.0/600.0 : 1.0))*600.0*o.strength;
            q->exit.react = o.react;
            C[e.car]->body.seat[e.seat] = o.M;
        }
        P.push_back(std::move(q));
    }
    ne = P.empty() ? 0 : int(P[0]->body.elem.size());
    cf.assign(NCF*C.size(),0.0);
    for(auto &q : P) q->du.assign(2*ne,0.0);

    es.assign(NS*ne*P.size(),0.0);
    sm.assign(4*ne*P.size(),0.0);
    rg.assign(NR*P.size(),0.0);
}

void human_coupling::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    read_map(p,d,pgc,true);

    for(auto &q : P)
    {
        q->body.place(q->x,p->j_dir==0 ? 0.5*(p->global_ymin+p->global_ymax) : q->y,map.ground(q->x,q->y),q->heading);
        // where the water is deeper than the person is tall: afloat, the head out
        const double deep = map.depth(map.at(q->x,q->y));
        if(deep>0.86*q->body.H)
        {
            q->body.pos(2) += deep-0.86*q->body.H;
            q->body.kinematics();
        }
        q->exit.stand = q->body.pos(2)-std::max(0.0,deep-0.86*q->body.H)-map.ground(q->x,q->y);
        if(q->exit.inside()) q->exit.pose(q->body,C[q->exit.car]->body,map,p->simtime);
        const human_map *g = &map;
        q->motor.setup(&q->body,[g](double x, double y) {return g->ground(x,y);});
        q->motor.place(q->heading);
        q->brain.setup(&q->body,&q->motor,&map);
        q->last = q->body.com;
    }

    const bool again = !restored.empty();
    for(auto &c : C)
    {
        c->body.place(c->x,c->y,c->heading,map);
        if(c->driver) c->driver->setup(&c->body,&map);
    }
    ckpt_apply(p);

    if(p->mpirank==0)
    {
        output_folder(outdir);
        if(!again)
        std::cout<<"Z 50: "<<P.size()<<(P.size()==1 ? " person, " : " persons, ")<<ne<<" elements each, "<<refuges.size()<<" refuge(s), ground map "
                 <<map.nx<<" x "<<map.ny<<(oneway ? ", one-way (A 510 11-13)" : "")<<std::endl;

        if(!C.empty()) cars_ini(p,again);

        // a restart (I 45): the files of the checkpoint continue (cut back to it)
        std::ofstream ev;
        if(reefckpt_open(ev,(outdir + "/REEF3D-Human-events.dat").c_str(),again ? 1 : 0))
        ev<<"# time [s] \t person \t event \t x [m] \t y [m] \t depth [m] \t velocity [m/s] \t depth x velocity [m2/s]"<<std::endl;

        for(auto &q : P)
        {
            std::ofstream f;
            if(!reefckpt_open(f,(outdir + "/REEF3D-Human-" + q->name + ".dat").c_str(),again ? 1 : 0)) continue;
            f<<"# "<<q->name<<": height "<<q->body.H<<" m, mass "<<q->body.M<<" kg"<<std::endl;
            f<<"# time  x y z(com)  vx vy vz  heading[deg]  mode(0 stand 1 walk 2 fall 3 down 4 getup 5 swim 6 afloat 7 run)  act(0 waiting 1 standing 2 going 3 bracing 4 swimming 5 down 6 arrived 7 gone)"
             <<"  depth u v  Fx Fy Fz(water, without buoyancy)[N]  buoyancy[N]  load_right load_left load_body[N]  margin[m]  lean[m]  power[W]  airway_under_water[s]  reserve  falls  steps"<<std::endl;
        }
    }
    started = true;
}

void human_coupling::start_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!started) ini(p,d,pgc);
    else if(p->simtime>=tmap) read_map(p,d,pgc,false);
    if(p->simtime>=tmap) tmap = p->simtime + 0.1;

    if(!P.empty()) share(pgc);
    if(!C.empty()) cars_advance(p,d,pgc);
    if(!C.empty() && !P.empty()) cars_people(p,pgc);
    if(!P.empty())
    {
        sample(p,d,pgc);
        advance(p,pgc);
        share(pgc);
    }
    events(p,pgc);
    print_log(p,pgc);
    print_surface(p,pgc);
}

void human_coupling::share(ghostcell *pgc)
{
    // the positions and the forces of the elements, from the rank of each person
    int rank;
    MPI_Comm_rank(pgc->mpi_comm,&rank);
    std::fill(es.begin(),es.end(),0.0);
    for(size_t n=0; n<P.size(); ++n)
    if(P[n]->owner==rank)
    for(int e=0; e<ne; ++e)
    {
        const human_body::element &E = P[n]->body.elem[e];
        double *b = &es[NS*(n*ne+e)];
        for(int c=0; c<3; ++c) b[c] = E.xw(c);
        for(int c=0; c<3; ++c) b[3+c] = P[n]->alive ? E.I(c) : 0.0;
        b[6] = P[n]->alive ? E.slope : 0.0;
        b[7] = P[n]->alive ? E.chi : 0.0;
    }
    MPI_Allreduce(MPI_IN_PLACE,es.data(),int(es.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
}

// -----------------------------------------------------------------------------------------------------------------
// the bodies over the time step, on their ranks
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::advance(lexer *p, ghostcell *pgc)
{
    const double dt = p->dt;
    const int ns = std::max(1,int(std::ceil(dt/dts-1.0e-9)));
    const double h = dt/ns;
    // the width of the force on the water: a Gaussian as wide as the 4-point kernel
    const double hc = p->j_dir==1 ? std::sqrt(hmin*std::max(hmin,p->DYM)) : hmin;
    const double eps = 1.03*hc;

    for(size_t n=0; n<P.size(); ++n)
    {
        person &q = *P[n];
        human_body &b = q.body;
        if(q.owner!=p->mpirank || !q.alive) continue;
        if(q.exit.inside()) continue;

        // the level of the water around the person: a plane through the ring
        const double *r = &rg[NR*n];
        const double xc = es[NS*n*ne], yc = es[NS*n*ne+1];
        double z0 = -1.0e20, sx = 0.0, sy = 0.0;
        const bool wet = r[0]>0.5;
        if(wet)
        {
            const double m = r[0];
            const double ex = r[2]/m, ey = r[3]/m, zm = r[1]/m;
            const double sxx = r[4]/m-ex*ex, sxy = r[5]/m-ex*ey, syy = r[6]/m-ey*ey, szx = r[7]/m-zm*ex, szy = r[8]/m-zm*ey;
            const double det = sxx*syy-sxy*sxy;
            if(p->j_dir==1 && m>5.5 && det>1.0e-3*sxx*syy+1.0e-12) {sx = (szx*syy-szy*sxy)/det; sy = (szy*sxx-szx*sxy)/det;}
            else if(p->j_dir==0 && m>1.5 && sxx>1.0e-9) sx = szx/sxx;
            sx = std::max(-0.6,std::min(0.6,sx)); sy = std::max(-0.6,std::min(0.6,sy));
            z0 = zm - sx*ex - sy*ey;
        }

        // the own disturbance: the force per height at the level of the element, of the elements close to it
        const double hz = 0.15;
        for(int e=0; e<ne; ++e)
        {
            human_body::element &E = b.elem[e];
            const double *s = &sm[4*(n*ne+e)];
            E.w.wet = false;
            if(s[3]<0.5 && !wet) continue;

            double fx = 0.0, fy = 0.0;
            for(int o=0; o<ne; ++o)
            {
                const human_body::element &O = b.elem[o];
                const double dz = std::fabs(O.xw(2)-E.xw(2));
                if(dz>=2.0*hz) continue;
                const double rr = (O.xw.head<2>()-E.xw.head<2>()).squaredNorm();
                const double w = kernel(dz/hz)/hz*std::exp(-rr/(2.0*eps*eps));
                fx += w*O.I(0); fy += w*O.I(1);
            }
            Eigen::Vector2d u(s[3]>0.5 ? s[0]/s[3] : 0.0,s[3]>0.5 ? s[1]/s[3] : 0.0);
            const double U = std::max(0.15,(u-E.vw.head<2>()).norm());
            const double c = reaction && !oneway ? 1.0/(4.0*std::sqrt(PI)*rho*eps*U) : 0.0;
            Eigen::Vector2d dq(c*fx,c*fy);
            const double lim = 0.8*U;
            if(dq.norm()>lim) dq *= lim/dq.norm();
            const double f = dt/(eps/U+dt);
            q.du[2*e] += f*(dq(0)-q.du[2*e]);
            q.du[2*e+1] += f*(dq(1)-q.du[2*e+1]);

            E.w.u = human_body::vec(u(0)+q.du[2*e],p->j_dir==1 ? u(1)+q.du[2*e+1] : 0.0,s[3]>0.5 ? s[2]/s[3] : 0.0);
            if(wet)
            {
                E.w.wet = true;
                E.w.zs = z0 + sx*(E.xw(0)-xc) + sy*(E.xw(1)-yc);
                E.w.sx = sx; E.w.sy = sy;
            }
        }

        // the others, where the elements of their pelvis were at the start of the step
        q.brain.others.clear();
        for(size_t o=0; o<P.size(); ++o)
        if(o!=n && !P[o]->exit.inside() && (es[NS*o*ne]-xc)*(es[NS*o*ne]-xc)+(es[NS*o*ne+1]-yc)*(es[NS*o*ne+1]-yc)<4.0)
        q.brain.others.push_back(Eigen::Vector2d(es[NS*o*ne],es[NS*o*ne+1]));

        // the cars: as obstacles, and those within reach
        std::vector<int> nearby;
        q.brain.cars.clear();
        for(size_t c=0; c<C.size(); ++c)
        {
            const car_body &k = C[c]->body;
            if(!C[c]->alive) continue;
            const double dist = (k.com-b.com).head<2>().norm();
            if(dist>q.brain.sight+k.radius()) continue;
            const Eigen::Vector2d e = k.R.col(0).head<2>().normalized();
            // (who swims drifts along with the water, as the car does)
            const Eigen::Vector2d vc = q.motor.swim ? Eigen::Vector2d(k.v.head<2>()-q.brain.current()) : Eigen::Vector2d(k.v.head<2>());
            q.brain.cars.push_back({k.com.head<2>()-k.cg(0)*e,e(0),e(1),0.5*k.L,0.5*k.B,vc});
            if(dist<k.radius()+1.5) nearby.push_back(int(c));
        }
        std::vector<double> pressed(nearby.empty() ? 0 : C.size(),0.0);

        b.clear_impulse();
        for(int it=0; it<ns; ++it)
        {
            const double t = p->simtime + it*h;
            for(human_body::contact &c : b.cp) map.contact(c.xw,c.g);
            if(!nearby.empty())
            for(human_body::contact &c : b.cp) cars_contact(c.xw,c.g,nearby,dt-it*h);
            q.brain.decide(t,h,q.motor);

            // the air
            const bool under = [&]()
            {
                for(const human_body::element &E : b.elem)
                if(E.seg==human_body::HEAD && E.w.wet) return b.airway()(2)<E.w.zs;
                return false;
            }();
            if(under) {q.under += h; q.undersum += h; q.reserve = std::max(0.0,q.reserve-h/60.0);}
            else {q.under = 0.0; q.reserve = std::min(1.0,q.reserve+h/10.0);}
            q.undermax = std::max(q.undermax,q.under);
            // without air for a minute: unconscious
            b.strength = q.reserve>0.0 ? (b.strength<0.5 ? 0.02 : 1.0) : 0.02;

            q.motor.control(h);
            b.step(h);

            if(!nearby.empty())
            for(const human_body::contact &c : b.cp)
            if(c.g.car>=0 && c.Fc.squaredNorm()>0.0)
            {
                vehicle &k = *C[c.g.car];
                k.Fp -= c.Fc*h; k.Tp -= (c.xw-k.body.com).cross(c.Fc)*h;
                pressed[c.g.car] += c.Fc.norm()*h/dt;
            }
        }
        q.hit = 0;
        for(size_t c=0; c<pressed.size(); ++c) if(pressed[c]>250.0 && C[c]->body.v.norm()>0.3) q.hit = int(c+1);
        q.hvmax = std::max(q.hvmax,q.brain.hv());
        q.way += (b.com-q.last).head<2>().norm();
        q.last = b.com;

        for(human_body::element &E : b.elem)
        {
            E.I /= dt;
            E.slope = E.chi>0.0 ? rho*cd*2.0*E.a*E.l*(E.w.u-E.vw).norm() : 0.0;
        }

        if(!std::isfinite(b.com.sum()) || !map.inside(b.com(0),b.com(1)))
        q.alive = false;
    }
}
