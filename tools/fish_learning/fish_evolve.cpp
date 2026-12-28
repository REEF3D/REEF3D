// Evolution of the learnt goal of the fish brain (X 213) across a school.
//
//   g++ -O3 -march=native -std=c++17 -fopenmp -I ../../src -I ../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY fish_evolve.cpp -o fish_evolve
//   ./fish_evolve evolve --gen 200 --pop 96 --seed 1 --learn 0 --out fish_brain_0.dat --log evolve.csv
//   ./fish_evolve test   --brain fish_brain_0.dat | rules | none  --worlds 200 [--learn 1] [--change noleft|slow|...] [--tracks t.csv]
//
// The brain is that of REEF3D itself: this file compiles src/6DOF_brain.cpp and src/6DOF_brain_net.cpp, so the
// fish_brain_<id>.dat that it writes makes the same decisions in a resolved body (X 193, X 212, X 213). Only the body is
// cheap here: the point with a heading of tools/fish_agents (validation 17 of Fish Swimming: L 1 m, 1 Hz, the constants
// of the resolved 2D swimmer), its gait critically damped as X 199.
//
// The body changes from world to world, so that a goal cannot live on the ways of one cheap body and swims in a resolved one too:
// its stride 0.4-0.6 L, its turn rate 0.6-1.3 b U/L, its slip across its axis -0.2 to 0.05 of its speed (the resolved swimmer:
// 0.56, 1.06, -0.1, validations 28 and 30), its response 0.4-1.0 s. (Evolved with one body a goal steered it well and
// missed the scent in the resolved one: validation 56.)
//
// The worlds (all drawn at random, the same for every fish of a generation, new ones every generation): a river of
// 0.1-0.3 m/s in any direction between two straight banks, which the fish sees within 1 L (X 193 D), a source of scent in it
// 1.5-6 m from either bank, 8-16 m upstream of the fish and up to 3 m to the side, its plume made of puffs
// (Farrell et al. 2002: they drift with the current and a meander of 10-30 % of it, grow, and are released at random, so
// the scent is patchy); the fish at any heading. (Evolved without banks a fish does not learn what a wall that it sees means, and
// swims off beside one: the senses that a world does not use must not be left out of it.) The task: to the source (within 0.75 L) in 120 s.
//
// The school is the population: every fish carries its own genes, they swim in the same water, and those that did best
// have the offspring. The fitness is the mean over the worlds of a generation: 1 + the share of the time left for a fish
// that arrives, else the share of the way it came closer (at most 0.8); less 0.05 times the mean cube of f a (the effort).
// The next school: the best 5 % go on unchanged, the rest are children of two parents (each the best of 4 drawn), every
// neuron from one of the two, plus a normal mutation of every gene (0.25 falling to 0.05 over the generations).
// The best of the last school is chosen on 50 worlds of its own; the tests use others again (the seeds are apart).
//
// "test" also changes the fish or the water as evolution never saw them (--change): noleft (one nostril blocked), weak (the scent a third),
// slow (the body turns at half the rate), gusty (the meander doubled).
// Architect: Hans Bihs
#include"../../src/6DOF_brain.cpp"
#include"../../src/6DOF_brain_net.cpp"

#include<cstdio>
#include<cstdlib>
#include<cstring>
#include<map>
#include<random>
#include<iostream>

typedef std::mt19937_64 rng;
static const double PI2 = 6.28318530717958647693;
static double uni(rng &r, double a, double b) {return a + (b - a)*double(r()>>11)/9007199254740992.0;}
static double gau(rng &r) {const double u = uni(r,1.0e-12,1.0), v = uni(r,0.0,1.0); return std::sqrt(-2.0*std::log(u))*std::cos(PI2*v);}

static const double T_END = 120.0, DT = 0.02, C_TH = 0.02, ARRIVED = 0.75;

struct change {bool noleft = false; double scent = 1.0, turn = 1.0, meander = 1.0;};

// a river with a patchy plume: the puffs at every 0.5 s, the scent at a point linear between them
struct world
{
    double ux, uz, sx, sz, x0, z0, h0;                       // the current, the source, the start
    double s, k, slip, tau;                                  // the body in this world
    double nx, nz, b0, b1;                                   // across the current; the banks at -b0 and b1 from the source
    struct puff {float x, z, a, s2;};                        // the place, the peak, 2 sigma^2
    std::vector<std::vector<puff> > P;
    world(unsigned long long seed, const change &c)
    {
        rng r(seed*7919ULL + 13ULL);
        const double U = uni(r,0.1,0.3), al = uni(r,0.0,PI2);
        ux = U*std::cos(al); uz = U*std::sin(al);
        sx = sz = 0.0;
        const double d = uni(r,8.0,16.0), y = uni(r,-3.0,3.0);
        nx = -std::sin(al); nz = std::cos(al);
        b0 = uni(r,1.5,6.0); b1 = uni(r,1.5,6.0);
        const double y1 = std::max(-b0 + 0.6, std::min(b1 - 0.6, y));
        x0 = d*std::cos(al) - y1*std::sin(al);
        z0 = d*std::sin(al) + y1*std::cos(al);
        h0 = uni(r,0.0,PI2);
        s = uni(r,0.4,0.6); k = uni(r,0.6,1.3); slip = uni(r,-0.2,0.05); tau = uni(r,0.4,1.0);
        const double me = c.meander*uni(r,0.1,0.3)*U, tm = uni(r,8.0,20.0);

        // the plume is there from the start: the puffs of the time before, as long as they stay within 25 m
        struct pf {double x, z, t, a;};
        std::vector<pf> Q;
        double w = 0.0;
        const double h = 0.1, t0 = -std::min(200.0, 25.0/U);
        int nout = 0;
        for(int n=0; t0 + n*h<T_END; ++n)
        {
            const double t = t0 + n*h;
            // the meander: a random walk that forgets over tm, across the current, the same for all puffs
            w += -h/tm*w + me*std::sqrt(2.0*h/tm)*gau(r);
            for(pf &q : Q) {q.x += h*(ux - w*std::sin(al)) + 0.03*std::sqrt(h)*gau(r)*0.5; q.z += h*(uz + w*std::cos(al)) + 0.03*std::sqrt(h)*gau(r)*0.5;}
            if(uni(r,0.0,1.0)<h*1.0) Q.push_back({sx + 0.05*gau(r), sz + 0.05*gau(r), t, uni(r,0.5,1.5)});
            if(!Q.empty() && t - Q.front().t>25.0/U) Q.erase(Q.begin());
            if(t>=nout*0.5 - 1.0e-9)
            {
                std::vector<puff> o;
                for(const pf &q : Q)
                {
                    const double s2 = 0.15*0.15 + 0.004*(t - q.t);      // sigma 0.15 m to 0.7 m after 100 s
                    o.push_back({float(q.x), float(q.z), float(c.scent*q.a*0.15*0.15/s2), float(2.0*s2)});
                }
                P.push_back(o);
                ++nout;
            }
        }
    }
    double smell(double t, double x, double z) const
    {
        const size_t k = std::min(P.size()-1, size_t(t/0.5));
        const double dt = t - 0.5*double(k), X = x - ux*dt, Z = z - uz*dt;       // the puffs of that time, drifted on
        double c = 0.0;
        for(const puff &q : P[k])
        {
            const double r2 = (q.x - X)*(q.x - X) + (q.z - Z)*(q.z - Z);
            if(r2<6.0*q.s2) c += q.a*std::exp(-r2/q.s2);
        }
        return c;
    }
};

struct result {double fit = 0.0, t = -1.0, effort = 0.0, closest = 0.0, learnt = 0.0;};

// one fish in one world; genes empty: the designed brain (the nose of X 212); nose false: no smell at all
static result swim(const world &W, const std::vector<double> &genes, bool learn, bool nose, const change &c, unsigned long long seed, FILE *tr = nullptr, int id = 0)
{
    std::vector<sixdof_brain::target_point> none;
    sixdof_brain B(0.5, 1.0, 1.0, 0.0, 1.0, 1.0, 1000.0, 1.0, 2, none, 0.49, 1.3, 0.8, 0.8);
    B.set_nose(C_TH);
    if(!genes.empty())
    B.set_net(genes, learn, seed);

    double x = W.x0, z = W.z0, h = W.h0, Ug = 0.0, t = 0.0, eff = 0.0, dmin = std::hypot(x,z);
    const double d0 = dmin;
    double g[3] = {1.0,1.0,0.0}, gr[3] = {0.0,0.0,0.0}, gt[3] = {1.0,1.0,0.0}, ts = 0.25;
    const std::vector<double> ls = {0.05,0.05};
    const std::vector<int> sd = {1,-1};
    const std::vector<double> lp = {0.0,0.0};
    std::vector<double> ua(2);
    result R;
    int n = 0;

    while(t<T_END)
    {
        for(int k=0; k<3; ++k)
        {
            const double lam = 4.744/ts;
            gr[k] += DT*(lam*lam*(gt[k] - g[k]) - 2.0*lam*gr[k]);
            g[k] += DT*gr[k];
        }
        const double tg = g[0]*g[1]*std::min(1.0,t);
        Ug += DT/(g[1]<0.5 ? 11.0 : W.tau)*(tg - Ug);
        const double Uw = W.s*Ug, v = W.slip*Uw;
        h += DT*W.k*c.turn*g[2]*Uw;
        const double ex = std::cos(h), ez = std::sin(h);
        x += DT*(Uw*ex - v*ez + W.ux);
        z += DT*(Uw*ez + v*ex + W.uz);
        // (a bank holds the fish 0.1 m off)
        {
            const double y = x*W.nx + z*W.nz, q = std::max(-W.b0 + 0.1, std::min(W.b1 - 0.1, y)) - y;
            x += q*W.nx; z += q*W.nz;
        }
        t += DT;
        eff += DT*std::pow(std::max(0.0,g[0]*g[1]),3.0);
        ++n;

        const Eigen::Vector3d e(ex,0.0,ez), l(-ez,0.0,ex), X(x,0.0,z), U(Uw*ex - v*ez + W.ux, 0.0, Uw*ez + v*ex + W.uz);
        ua[0] = ua[1] = -Uw;                                 // the probes at the head (B1)
        B.sense(DT,e,l,X,U,&lp,ls,sd,&ua);
        if(nose && n%5==0)
        {
            // the nostrils, as in REEF3D: ahead of the snout, 0.06 L to both sides
            const double hx = x + 0.52*ex, hz = z + 0.52*ez;
            const double cp = c.noleft ? 0.0 : W.smell(t, hx - 0.06*ez, hz + 0.06*ex), cm = W.smell(t, hx + 0.06*ez, hz - 0.06*ex);
            B.smell(5.0*DT, cp, cm);
        }
        const double d = std::hypot(x,z);
        dmin = std::min(dmin,d);
        if(d<ARRIVED)
        {
            R.t = t;
            break;
        }
        if(B.due(t))
        {
            // the rays from the snout to the banks
            std::vector<double> vis;
            const double ys = (x + 0.5*ex)*W.nx + (z + 0.5*ez)*W.nz;
            for(double a : sixdof_brain::rays())
            {
                const double en = (std::cos(a)*ex - std::sin(a)*ez)*W.nx + (std::cos(a)*ez + std::sin(a)*ex)*W.nz;
                const double dn = en>0.0 ? W.b1 - ys : W.b0 + ys;
                vis.push_back(std::fabs(en)>1.0e-9 ? std::max(0.0,dn)/std::fabs(en) : 1.0e9);
            }
            const sixdof_brain::decision q = B.decide(t,g[0],g[1],g[2],&vis);
            gt[0] = q.f; gt[1] = q.a; gt[2] = q.b;
            ts = 0.5/std::max(g[0],0.1);
            if(tr)
            std::fprintf(tr,"%d,%.2f,%.3f,%.3f,%.3f,%d,%.4f,%.4f\n",id,t,x,z,h,B.last().mode,B.last().cp,B.last().cm);
        }
    }
    R.effort = eff/t;
    R.closest = dmin;
    R.learnt = B.net().learnt();
    R.fit = (R.t>0.0 ? 1.0 + (1.0 - R.t/T_END) : 0.8*std::max(0.0, 1.0 - dmin/d0)) - 0.05*R.effort;
    return R;
}

static std::vector<world> worlds(unsigned long long first, int n, const change &c)
{
    std::vector<world> W;
    for(int k=0; k<n; ++k)
    W.emplace_back(first + k, c);
    return W;
}

int main(int argc, char **argv)
{
    std::map<std::string,std::string> o;
    for(int k=2; k+1<argc; k+=2)
    o[std::string(argv[k]).substr(2)] = argv[k+1];
    auto num = [&](const char *k, double d) {return o.count(k) ? std::atof(o[k].c_str()) : d;};
    const std::string what = argc>1 ? argv[1] : "";
    change c;

    if(what=="evolve")
    {
        const int G = int(num("gen",200)), N = int(num("pop",96)), K = int(num("worlds",6)), seed = int(num("seed",1)), nel = std::max(1,N/20);
        const bool learn = num("learn",0)>0.0;
        const int ng = sixdof_brain_net::n_genes, nx = sixdof_brain_net::nx, nh = sixdof_brain_net::nh;
        rng r(1000003ULL*seed);
        std::vector<std::vector<double> > P(N, std::vector<double>(ng));
        for(auto &g : P) for(double &q : g) q = 0.5*gau(r);
        FILE *lg = o.count("log") ? std::fopen(o["log"].c_str(),"w") : nullptr;
        if(lg) std::fprintf(lg,"generation,best,mean,arrived\n");
        std::vector<double> F(N), A(N);
        std::vector<int> I(N);

        for(int n=0; n<=G; ++n)
        {
            const bool last = (n==G);
            // the last school is judged on 50 worlds of its own
            const std::vector<world> W = worlds(last ? 900000000ULL + 1000ULL*seed : 1000ULL*(1000ULL*seed + n), last ? 50 : K, c);
            #pragma omp parallel for schedule(dynamic)
            for(int i=0; i<N; ++i)
            {
                F[i] = A[i] = 0.0;
                for(size_t k=0; k<W.size(); ++k)
                {
                    const result R = swim(W[k],P[i],learn,true,c,1);
                    F[i] += R.fit/W.size();
                    A[i] += (R.t>0.0)/double(W.size());
                }
            }
            for(int i=0; i<N; ++i) I[i] = i;
            std::sort(I.begin(),I.end(),[&](int a, int b){return F[a]>F[b] || (F[a]==F[b] && a<b);});
            double m = 0.0, a = 0.0;
            for(int i=0; i<N; ++i) {m += F[i]/N; a += A[i]/N;}
            if(lg) {std::fprintf(lg,"%d,%.4f,%.4f,%.4f\n",n,F[I[0]],m,a); std::fflush(lg);}
            if(n%20==0 || last) {std::printf("generation %d: best %.3f, the school %.3f, %.0f %% arrive\n",n,F[I[0]],m,100.0*a); std::fflush(stdout);}
            if(last)
            break;

            const double sm = 0.25*std::pow(0.2,double(n)/G);
            std::vector<std::vector<double> > Q;
            for(int e=0; e<nel; ++e) Q.push_back(P[I[e]]);
            auto parent = [&]() {int b = int(r()%N); for(int k=1; k<4; ++k) {const int q = int(r()%N); if(F[q]>F[b]) b = q;} return b;};
            while(int(Q.size())<N)
            {
                const std::vector<double> &a1 = P[parent()], &b1 = P[parent()];
                std::vector<double> q = a1;
                for(int i=0; i<nh; ++i)
                if(r()&1ULL)
                {
                    // a neuron: its inputs and its outputs together
                    for(int j=0; j<nx; ++j) q[i*nx + j] = b1[i*nx + j];
                    for(int j=0; j<nh; ++j) q[nh*nx + i*nh + j] = b1[nh*nx + i*nh + j];
                    for(int z=0; z<sixdof_brain_net::nz; ++z) q[nh*nx + nh*nh + z*(nh + 1) + i] = b1[nh*nx + nh*nh + z*(nh + 1) + i];
                }
                for(double &x : q) x = std::max(-6.0,std::min(6.0, x + sm*gau(r)));
                Q.push_back(q);
            }
            P.swap(Q);
        }
        const std::string out = o.count("out") ? o["out"] : "fish_brain_0.dat";
        sixdof_brain_net::write(out,P[I[0]],"fish_evolve, seed " + std::to_string(seed) + ", " + std::to_string(G) + " generations of " + std::to_string(N) + " fish, "
                                + std::to_string(K) + " worlds each, learning " + (learn ? "on" : "off"));
        if(lg) std::fclose(lg);
        return 0;
    }

    if(what=="test")
    {
        const std::string b = o.count("brain") ? o["brain"] : "rules", ch = o.count("change") ? o["change"] : "";
        if(ch=="noleft") c.noleft = true;
        if(ch=="weak") c.scent = 1.0/3.0;
        if(ch=="slow") c.turn = 0.5;
        if(ch=="gusty") c.meander = 2.0;
        std::vector<double> g;
        std::string msg;
        if(b!="rules" && b!="none" && !sixdof_brain_net::read(b,g,msg))
        {
            std::printf("%s\n",msg.c_str());
            return 1;
        }
        const int n = int(num("worlds",200));
        const std::vector<world> W = worlds(5000000000ULL + 1000000ULL*(unsigned long long)(num("set",0)), n, c);
        std::vector<result> R(n);
        FILE *tr = o.count("tracks") ? std::fopen(o["tracks"].c_str(),"w") : nullptr;
        if(tr)
        {
            std::fprintf(tr,"world,t,x,z,h,mode,cp,cm\n");
            for(int k=0; k<n; ++k) R[k] = swim(W[k],g,num("learn",0)>0.0,b!="none",c,1,tr,k);
            std::fclose(tr);
        }
        else
        {
            #pragma omp parallel for schedule(dynamic)
            for(int k=0; k<n; ++k) R[k] = swim(W[k],g,num("learn",0)>0.0,b!="none",c,1);
        }
        double a = 0.0, t = 0.0, f = 0.0, e = 0.0, l = 0.0;
        for(const result &q : R) {f += q.fit/n; e += q.effort/n; l += q.learnt/n; if(q.t>0.0) {a += 1.0; t += q.t;}}
        std::printf("%s,%s,%d,arrived %.3f,time %.1f,fitness %.4f,effort %.3f,learnt %.3f\n",b.c_str(),ch.empty() ? "as evolved" : ch.c_str(),n,a/n,a>0.0 ? t/a : 0.0,f,e,l);
        return 0;
    }
    std::printf("fish_evolve evolve | test (see the head of fish_evolve.cpp)\n");
    return 1;
}
