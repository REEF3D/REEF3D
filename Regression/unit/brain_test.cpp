// Standalone check of the brain of a deforming 6DOF body (X 193, src/6DOF_brain.cpp) in closed loop with a
// kinematic swimmer: no MPI, no REEF3D solver.
// Build:  g++ -O2 -std=c++17 -I../../src -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY brain_test.cpp -o brain_test
// Run:    ./brain_test          (./brain_test --dump file: the senses and decisions for fish_senses_check.py)
// The swimmer (L = 1 m, f0 = 1 Hz, in the x-z plane): the gait follows the targets of the brain with
// critically damped dynamics, the speed of the gait f a L with 0.8 s, the speed through the water s U_g
// (s = 0.48 L per beat as the 2D swimmer of validation 08; a gliding body slows down with 2.5 s), the turn
// rate 1.3 b U_w/L, a uniform current.
// Checks: the estimate of the stride and of the current (0.2 m/s along x, along x + z, none); station
// holding in a current (the fish faces it and stays at the target; starting close to it, no glide before the
// current is known); a target ahead in still water at
// U_des (the frequency U_des/(s L)); a moving target; the own turn on the lateral line (-0.5 b q at the
// head) is no escape, a stimulus is, also a short one (0.05 T, tested every step); at a station in still water the fish glides (amplitude 0) and bursts
// (burst and coast), early enough for the coast to stop it there; the stride prior and the turn rate of a
// body (X 200): a slow swimmer with a weak turn, a body that turns away from its bias (also when it avoids a
// wall it sees); a body still
// accelerating when the brain starts sees no headwind; a body that keeps its speed when its gait slows
// (X 201) sees no tailwind; a restart from the checkpoint of the brain continues it exactly (in a current and
// while gliding); up a scent through a gap of 0.4 L in a wall across the current, and out of the corner between a skewed
// wall and the bank, round its end (patch 0064).
// Architect: Hans Bihs
#include"../../src/6DOF_brain.cpp"
#include"../../src/6DOF_brain_net.cpp"

#include<cstdio>
#include<iostream>
#include<string>
#include<vector>
#include<functional>
#include<array>
#include<algorithm>

static int nfail = 0, npass = 0;
static const double pi_ = 3.14159265358979323846;
static void check(bool ok, const std::string &what)
{
    if(ok) ++npass;
    else ++nfail;
    std::cout<<(ok ? "  ok    " : "  FAIL  ")<<what<<std::endl;
}

struct swimmer
{
    double x = 1.6, z = 3.0, h = 0.0, Ug = 0.0;
    double g[3] = {1.0, 1.0, 0.0}, gr[3] = {0.0, 0.0, 0.0}, gt[3] = {1.0, 1.0, 0.0}, ts[3] = {0.25, 0.25, 0.25};
    double s_true = 0.48, k_true = 1.3, tau_true = 0.8, tau_down = 0.0, tau_glide = 2.5, C_brake = 0.0, nb_true = 0.0, rest_tc = 0.0, cx = 0.0, cz = 0.0;
    double stim_t = -1.0, stim_w = 0.5, stim_a = 3.0;      // a pressure pulse across the head at this time for stim_w (a startle stimulus)
    double Ls = 1.0, fs = 1.0;                // the length and the base frequency of the swimmer (1 m, 1 Hz)
    // B1: the probes also give the flow along the axis relative to the hull (the head ones, s/L < 0.1, the speed
    // through the water, those behind 0.6 of it as in a boundary layer); the body slips across its axis at slip_true
    // times its speed through the water
    bool probes = false;
    double slip_true = 0.0;
    // a straight wall through (wx, wz) with the normal (wnx, wnz) pointing away from the fish (wnx = wnz = 0: none),
    // seen by the vision of the brain (rays from the head, 0.5 L ahead of the CoG)
    double wx = 0.0, wz = 0.0, wnx = 0.0, wnz = 0.0, wmin = 1.0e9;
    // walls: segments (x1, z1, x2, z2), seen by the vision and felt by the body (three points on its axis, 0.05 L thick,
    // are pushed off them; the push takes the speed)
    std::vector<std::array<double,4> > seg;
    bool second = false;
    sixdof_brain::decision pend;
    std::vector<sixdof_brain::decision> log;
    std::vector<sixdof_brain::record> rec;      // the record of the brain at each decision
    std::vector<std::array<double,4> > track;   // t, x, z, h
    int nesc = 0;
    std::function<void(sixdof_brain&, const swimmer&, double)> cue;     // what the ear hears and the nose smells, before a decision

    void target(const sixdof_brain::decision &d, bool two)
    {
        const double f[3] = {two ? d.f2 : d.f, two ? d.a2 : d.a, two ? d.b2 : d.b};
        const double t = two ? d.ts2 : d.ts;
        for(int k=0; k<3; ++k)
        {
            gt[k] = f[k];
            ts[k] = (t>0.0) ? t : 0.5/std::max(g[0], 0.1*fs);
        }
    }

    // advance to t1 in steps of dt, the brain sensing every step and deciding when due
    void run(sixdof_brain &B, double &t, double t1, double dt = 0.01)
    {
        const double rho = 1000.0;
        while(t<t1 - 1.0e-12)
        {
            for(int k=0; k<3; ++k)
            {
                const double lam = 4.744/ts[k];
                gr[k] += dt*(lam*lam*(gt[k] - g[k]) - 2.0*lam*gr[k]);
                g[k] += dt*gr[k];
            }
            if(second && t>=pend.t2)
            {
                target(pend, true);
                second = false;
            }
            // the speed rises with tau_true; it falls with tau_glide when gliding, with tau_down (0: tau_true)
            // when the gait only slows down
            const double gt_ = g[0]*g[1]*Ls;
            // (nb_true > 0: swimming, it follows the gait over nb_true tail beats, the time nb_true/f, the gait
            // ramping up over 1 s, as the 2D swimmer of REEF3D, validation 23)
            if(nb_true>0.0 && g[1]>=0.5)
            Ug += dt*std::max(g[0], 0.1*fs)/nb_true*(gt_*std::min(1.0, t/(1.0/fs)) - Ug);
            else
            Ug += dt/(g[1]<0.5 ? tau_glide : ((gt_<Ug && tau_down>0.0) ? tau_down : tau_true))*(gt_ - Ug);
            // the bent body brakes the glide like a quadratic drag, dU/dt = -C_brake (|b|/2.5) U^2 (validation 18)
            if(g[1]<0.5)
            Ug -= dt*C_brake*std::min(1.0, std::fabs(g[2])/2.5)*s_true*Ug*std::fabs(Ug);
            const double Uw = s_true*Ug*(nb_true>0.0 ? 1.0 : std::min(1.0, t/(1.0/fs)));
            // (between walls it also turns on the spot, by its tail beat)
            h += dt*k_true*g[2]*(seg.empty() ? Uw : std::max(Uw, 0.4*s_true*g[0]*g[1]*Ls))/Ls;
            const Eigen::Vector3d ex(std::cos(h), 0.0, std::sin(h)), el(-std::sin(h), 0.0, std::cos(h));
            // (rest_tc > 0: the body at rest over the ground at t = 0 in the current, as REEF3D starts it: the water
            // passing it, -c along the axis, decays with rest_tc)
            const double Er = (rest_tc>0.0) ? std::exp(-t/rest_tc) : 0.0, ce = cx*ex(0) + cz*ex(2);
            x += dt*(Uw*ex(0) + cx - Er*ce*ex(0) + slip_true*Uw*el(0));
            z += dt*(Uw*ex(2) + cz - Er*ce*ex(2) + slip_true*Uw*el(2));
            for(int it=0; it<3; ++it)
            for(const auto &w : seg)
            for(double e : {0.5*Ls, 0.0, -0.5*Ls})
            {
                const double px = x + e*ex(0), pz = z + e*ex(2), dx = w[2] - w[0], dz = w[3] - w[1];
                const double q = std::max(0.0, std::min(1.0, ((px - w[0])*dx + (pz - w[1])*dz)/(dx*dx + dz*dz)));
                const double rx = px - w[0] - q*dx, rz = pz - w[1] - q*dz, r = std::hypot(rx, rz);
                if(r<0.05*Ls && r>0.0)
                {
                    x += (0.05*Ls - r)*rx/r;
                    z += (0.05*Ls - r)*rz/r;
                    Ug = std::max(0.0, Ug + std::min(0.0, (0.05*Ls - r)*(rx*ex(0) + rz*ex(2))/r/dt/s_true));
                }
            }
            t += dt;
            track.push_back({t, x, z, h});

            // the lateral line: 10 stations on both sides; at the head the signal of the own turn
            // (-0.5 b q_w across) and the stimulus
            const double q = 0.5*rho*std::max(Uw, 0.1*Ls*fs)*std::max(Uw, 0.1*Ls*fs);
            const double dp = -0.5*g[2]*q + ((stim_t>0.0 && t>stim_t - 0.5*stim_w && t<=stim_t + 0.5*stim_w) ? stim_a*q : 0.0);
            std::vector<double> llp, lls, lua;
            std::vector<int> lsd;
            for(int s=0; s<10; ++s)
            for(int sd : {1, -1})
            {
                lls.push_back((s + 0.5)/10.0);
                lsd.push_back(sd);
                llp.push_back((s + 0.5)/10.0<0.35 ? 0.5*sd*dp : 0.0);
                lua.push_back(-(Uw - Er*ce)*((s + 0.5)/10.0<0.1 ? 1.0 : 0.6));
            }
            const Eigen::Vector3d c(x, 0.0, z), U = Uw*ex + Eigen::Vector3d(cx, 0.0, cz);
            const Eigen::Vector3d U2 = U + slip_true*Uw*el;
            B.sense(dt, ex, el, c, slip_true!=0.0 ? U2 : U, &llp, lls, lsd, probes ? &lua : nullptr);

            // the wall: the closest approach of the body (head and tail) to it
            std::vector<double> vis;
            if(wnx!=0.0 || wnz!=0.0)
            {
                for(double e : {0.5*Ls, -0.5*Ls})
                wmin = std::min(wmin, (wx - (x + e*ex(0)))*wnx + (wz - (z + e*ex(2)))*wnz);
                const double D = B.vision_range();
                for(double a : sixdof_brain::rays())
                {
                    const Eigen::Vector3d e = std::cos(a)*ex + std::sin(a)*el;
                    const double en = e(0)*wnx + e(2)*wnz, dn = (wx - (x + 0.5*Ls*ex(0)))*wnx + (wz - (z + 0.5*Ls*ex(2)))*wnz;
                    vis.push_back((en>1.0e-12 && dn>=0.0) ? std::min(D, dn/en) : D);
                }
            }

            if(!seg.empty())
            for(double a : sixdof_brain::rays())
            {
                const Eigen::Vector3d e = std::cos(a)*ex + std::sin(a)*el;
                const double hx = x + 0.5*Ls*ex(0), hz = z + 0.5*Ls*ex(2);
                double dm = B.vision_range();
                for(const auto &w : seg)
                {
                    const double dx = w[2] - w[0], dz = w[3] - w[1], de = e(0)*dz - e(2)*dx;
                    if(std::fabs(de)<1.0e-12)
                    continue;
                    const double r = ((w[0] - hx)*dz - (w[1] - hz)*dx)/de, q = ((w[0] - hx)*e(2) - (w[1] - hz)*e(0))/de;
                    if(r>=0.0 && q>=0.0 && q<=1.0)
                    dm = std::min(dm, r);
                }
                vis.push_back(dm);
            }

            // the escape: a reflex every step (patch 0036); else a decision when due
            sixdof_brain::decision e = B.reflex(t, g[0], g[1], g[2]);
            if(e.on || B.due(t))
            {
                if(cue && !e.on)
                cue(B, *this, t);
                sixdof_brain::decision d = e.on ? e : B.decide(t, g[0], g[1], g[2], vis.empty() ? nullptr : &vis);
                if(d.on)
                {
                    target(d, false);
                    second = d.second;
                    pend = d;
                    log.push_back(d);
                    rec.push_back(B.last());
                    if(B.last().mode==2)
                    ++nesc;
                }
            }
        }
    }
};

static sixdof_brain brain(double Udes, double th, const std::vector<sixdof_brain::target_point> &tp, double s0 = 0.0,
                          double k = 0.0, double bmax = 1.0, double tau_u = 0.0, double tau_d = 0.0, double nb = 0.0, double ssd = 0.0)
{
    // U_des, b_max, no vision, th_esc, f0 1 Hz, L 1 m, rho 1000, start 2 s, lateral axis z (2D), X 200 s0 k,
    // X 201 tau_u tau_d, X 202 n n, X 203 sd
    return sixdof_brain(Udes, bmax, 0.0, th, 1.0, 1.0, 1000.0, 2.0, 2, tp, s0, k, tau_u, tau_d, nb, nb, ssd);
}

static double mean_dist(const swimmer &S, double t0, std::function<std::array<double,2>(double)> T, double *mx = nullptr)
{
    double sum = 0.0, m = 0.0;
    int n = 0;
    for(const auto &p : S.track)
    if(p[0]>t0)
    {
        const auto q = T(p[0]);
        const double d = std::hypot(p[1] - q[0], p[2] - q[1]);
        sum += d; m = std::max(m, d); ++n;
    }
    if(mx) *mx = m;
    return n>0 ? sum/n : 0.0;
}

// what the brain perceived and decided at each decision, a line of JSON as over the link of X 191, for the check of the Python
// form of the brain (fish_senses_check.py): a fish that smells and hears
static int dump(const char *file)
{
    FILE *f = std::fopen(file,"w");
    if(!f)
    return 1;
    for(int c=0; c<3; ++c)
    {
        swimmer S; S.cx = 0.2; S.cz = c==1 ? 0.05 : 0.0; S.x = 9.0; S.z = 4.5; S.h = 2.0; S.probes = (c==1);
        std::vector<sixdof_brain::target_point> tp;
        if(c==2) tp.push_back({0.0, 6.0, 0.0, 5.5});
        sixdof_brain B = brain(0.5, 0.0, tp);
        B.set_nose(0.02);
        B.set_ear(0.01, 0.5);
        std::fprintf(f,"{\"hello\":1,\"L\":1.0,\"f0\":1.0,\"rho\":1000.0,\"U_des\":0.5,\"b_max\":1.0,\"D\":0.0,\"th_esc\":0.0,\"twoD\":1,\"kappa\":%d,\"c_th\":0.02,\"flee_lo\":0.01,\"flee_hi\":0.5}\n",c==1 ? 1 : 0);
        double cp = 0.0, cm = 0.0, lo = 0.0, hi = 0.0;
        Eigen::Vector3d d = Eigen::Vector3d::Zero();
        S.cue = [&](sixdof_brain &b, const swimmer &q, double t)
        {
            const double y = q.z - 3.0 - 0.4*std::sin(0.3*q.x - 0.1*t), s = 0.4, k = q.x>0.0 ? 0.1*std::exp(-0.5*y*y/s/s) : 0.0;
            cp = k*(1.0 - 0.06*y/s/s*std::cos(q.h)); cm = k*(1.0 + 0.06*y/s/s*std::cos(q.h));
            lo = (t>25.0 && t<27.0) ? 0.02 : 0.001; hi = (t>40.0 && t<41.0) ? 0.8 : 0.1;
            d = Eigen::Vector3d(1.0, 0.0, 0.5).normalized();
            b.smell(0.1, cp, cm);
            b.hear(lo, hi, d);
        };
        double t = 0.0;
        while(t<60.0)
        {
            const size_t n = S.rec.size();
            S.run(B, t, t + 0.01);
            if(S.rec.size()==n)
            continue;
            const sixdof_brain::perception &q = B.perceived();
            const sixdof_brain::record &r = B.last();
            std::fprintf(f,"{\"t\":%.17g,\"f\":%.17g,\"a\":%.17g,\"b\":%.17g,\"pos\":[%.17g,0.0,%.17g],\"axis\":[%.17g,0.0,%.17g],\"lat\":[%.17g,0.0,%.17g],\"U\":%.17g,",
                         r.t,S.g[0],S.g[1],S.g[2],q.c(0),q.c(2),q.ex(0),q.ex(2),q.el(0),q.el(2),q.U);
            if(q.target)
            std::fprintf(f,"\"target\":[%.17g,0.0,%.17g],",q.T(0),q.T(2));
            for(int w=0; w<4; ++w)
            {
                std::fprintf(f,"\"%s\":[",w==0 ? "ll_p" : (w==1 ? "ll_s" : (w==2 ? "ll_side" : "ll_ua")));
                const size_t m = (w==3) ? q.llua.size() : q.llp.size();
                for(size_t k=0; k<m; ++k)
                std::fprintf(f,"%.17g%s",w==0 ? q.llp[k] : (w==1 ? B.ll_s()[k] : (w==2 ? double(B.ll_side()[k]) : q.llua[k])),k+1<m ? "," : "");
                std::fprintf(f,"],");
            }
            std::fprintf(f,"\"c_p\":%.17g,\"c_m\":%.17g,\"a_lo\":%.17g,\"a_hi\":%.17g,\"sound_dir\":[%.17g,0.0,%.17g],\"own\":{\"f\":%.17g,\"a\":%.17g,\"b\":%.17g,\"mode\":%d}}\n",
                         q.cp,q.cm,q.hlo,q.hhi,q.hdir(0),q.hdir(2),r.Ff,r.Fa,r.Fb,r.mode);
        }
    }
    std::fclose(f);
    return 0;
}

int main(int argc, char **argv)
{
    if(argc>2 && std::string(argv[1])=="--dump")
    return dump(argv[2]);

    // 1. station in a current of 0.2 m/s along x: the estimate and the station
    {
        swimmer S; S.cx = 0.2;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 20.0);
        const auto &r = B.last();
        check(std::fabs(r.s - 0.48)<0.03, "current 0.2: stride "+std::to_string(r.s)+" (0.48)");
        check(std::fabs(r.cx - 0.2)<0.03 && std::fabs(r.cz)<0.03, "current 0.2: current ("+std::to_string(r.cx)+", "+std::to_string(r.cz)+") (0.2, 0)");
        double mx;
        const double md = mean_dist(S, 12.0, [](double){return std::array<double,2>{3.5, 3.0};}, &mx);
        check(md<0.3, "current 0.2: station held after 12 s, mean distance "+std::to_string(md)+" m (max "+std::to_string(mx)+")");
        double hx = 0.0; int n = 0;
        for(const auto &p : S.track) if(p[0]>14.0) {hx += std::cos(p[3]); ++n;}
        check(hx/n< -0.9, "current 0.2: facing the current, mean cos(heading) "+std::to_string(hx/n));
        check(S.nesc==0, "current 0.2: no escape from the own turns ("+std::to_string(S.nesc)+")");
        const double fm = S.log.back().f;
        check(std::fabs(fm*0.48 - 0.2)<0.08, "current 0.2: swimming at the current speed, f = "+std::to_string(fm)+" Hz");
    }

    // 1b. the same current, the fish starting 0.4 m downstream of the station and facing it: it arrives before
    // it has learnt the current and must not glide there (a glide stops the estimate, the fish drifts off)
    {
        swimmer S; S.cx = 0.2; S.x = 3.9; S.h = 3.14159265358979323846;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 20.0);
        double mx;
        const double md = mean_dist(S, 8.0, [](double){return std::array<double,2>{3.5, 3.0};}, &mx);
        check(md<0.15 && mx<0.3, "current 0.2, start 0.4 m from the station: held after 8 s, mean distance "+std::to_string(md)+" m (max "+std::to_string(mx)+")");
    }

    // 2. a diagonal current of 0.2 m/s
    {
        swimmer S; S.cx = S.cz = 0.2/std::sqrt(2.0);
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 20.0);
        const auto &r = B.last();
        check(std::fabs(r.cx - S.cx)<0.03 && std::fabs(r.cz - S.cz)<0.03, "diagonal current: ("+std::to_string(r.cx)+", "+std::to_string(r.cz)+")");
        const double md = mean_dist(S, 12.0, [](double){return std::array<double,2>{3.5, 3.0};});
        check(md<0.3, "diagonal current: station held, mean distance "+std::to_string(md)+" m");
    }

    // 3. still water, a target 6 m ahead: no current, the frequency U_des/(s L)
    {
        swimmer S;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 9.0, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 8.0);
        const auto &r = B.last();
        check(std::hypot(r.cx, r.cz)<0.03, "still water: current "+std::to_string(std::hypot(r.cx, r.cz))+" m/s");
        check(std::fabs(S.log.back().f - 0.5/0.48)<0.06, "still water: f = "+std::to_string(S.log.back().f)+" Hz (U_des/(s L) = 1.04)");
        check(std::fabs(S.z - 3.0)<0.05, "still water: straight, z = "+std::to_string(S.z));
    }

    // 3b. still water, a station: the fish glides at it (burst and coast) instead of circling
    {
        swimmer S;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        int nglide = 0;
        S.run(B, t, 25.0);
        for(size_t k=0; k<S.log.size(); ++k)
        if(S.log[k].a==0.0)
        ++nglide;
        const double md = mean_dist(S, 12.0, [](double){return std::array<double,2>{3.5, 3.0};});
        check(nglide>S.log.size()/3, "still water station: gliding at "+std::to_string(nglide)+" of "+std::to_string(S.log.size())+" decisions");
        double mx;
        const double md2 = mean_dist(S, 12.0, [](double){return std::array<double,2>{3.5, 3.0};}, &mx);
        check(md<0.5 && mx<0.55, "still water station: within the burst distance 0.5 L after 12 s, mean "+std::to_string(md2)+" m, max "+std::to_string(mx));
        const auto &r = B.last();
        check(std::hypot(r.cx, r.cz)<0.05, "still water station: no current from the gliding, |c| = "+std::to_string(std::hypot(r.cx, r.cz))+" m/s");
    }

    // 3c. the early glide: the fish stops beating its tail before the station and coasts to it
    {
        swimmer S;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        double d0 = -1.0;
        S.run(B, t, 30.0);
        for(size_t k=0; k<S.log.size() && d0<0.0; ++k)
        if(S.log[k].a==0.0)
        {
            const auto &p = *std::lower_bound(S.track.begin(), S.track.end(), std::array<double,4>{S.log[k].t, 0.0, 0.0, 0.0});
            d0 = std::hypot(p[1] - 3.5, p[2] - 3.0);
        }
        check(d0>0.3, "early glide: the first glide starts "+std::to_string(d0)+" m before the station (> 0.25 L)");
        double mx;
        const double md = mean_dist(S, 12.0, [](double){return std::array<double,2>{3.5, 3.0};}, &mx);
        check(md<0.2 && mx<0.25, "early glide: at the station after 12 s, mean distance "+std::to_string(md)+" m, max "+std::to_string(mx));
    }

    // 3d. the stride prior and the turn rate of a body (X 200): a slow swimmer (0.2 L per beat) with a weak
    // turn (0.5 b U/L), the target 2 m ahead and 1 m to the side; with the defaults (0.5, 1.3) the stride
    // is held at 0.25 or more and the fish sees a current that is not there
    for(int body=0; body<2; ++body)
    {
        swimmer S; S.s_true = 0.2; S.k_true = 0.5;
        sixdof_brain B = body ? brain(0.2, 1.5, {{0.0, 3.6, 0.0, 4.0}}, 0.2, 0.5) : brain(0.2, 1.5, {{0.0, 3.6, 0.0, 4.0}});
        double t = 0.0;
        S.run(B, t, 12.0);
        const auto &r = B.last();
        const double c = std::hypot(r.cx, r.cz);
        if(body)
        {
            check(std::fabs(r.s - 0.2)<0.02 && c<0.03, "X 200 0.2 0.5: stride "+std::to_string(r.s)+" (0.2), no current, |c| = "+std::to_string(c)+" m/s");
            S.run(B, t, 30.0);
            const double md = mean_dist(S, 20.0, [](double){return std::array<double,2>{3.6, 4.0};});
            check(md<0.3, "X 200 0.2 0.5: at the target, mean distance "+std::to_string(md)+" m");
        }
        else
        check(r.s>=0.25 && c>0.03, "no X 200: stride "+std::to_string(r.s)+", a false current "+std::to_string(c)+" m/s");
    }

    // 3e. a body that turns away from its bias (k = -0.9, the 3D salmon with the uniform bias, validation
    // 13): with X 200 k -0.9 it reaches a target 2 m ahead and 1.5 m to the side; with the default 1.3 not
    for(int body=0; body<2; ++body)
    {
        swimmer S; S.k_true = -0.9;
        sixdof_brain B = body ? brain(0.4, 1.5, {{0.0, 3.6, 0.0, 4.5}}, 0.0, -0.9) : brain(0.4, 1.5, {{0.0, 3.6, 0.0, 4.5}});
        double t = 0.0;
        S.run(B, t, 25.0);
        const double md = mean_dist(S, 15.0, [](double){return std::array<double,2>{3.6, 4.5};});
        if(body)
        check(md<0.4, "X 200 k -0.9: at the target, mean distance "+std::to_string(md)+" m");
        else
        check(md>1.0, "k -0.9 without X 200: away from the target, mean distance "+std::to_string(md)+" m");
    }

    // 3e2. avoidance with a body that turns away from its bias (k = -0.9): a wall 1.2 m ahead at 60 deg to the path,
    // a target beyond it; the fish turns away from the wall to the side with the longer rays (vision 1.5 L). Before
    // patch 0034 the avoidance bias ignored the sign of k and turned such a body into the wall
    {
        for(double k : {1.3, -0.9})
        {
            swimmer S; S.k_true = k;
            const double an = 60.0*3.14159265358979323846/180.0;
            S.wx = 3.2; S.wz = 3.0; S.wnx = std::sin(an); S.wnz = -std::cos(an);
            sixdof_brain B(0.5, 1.0, 1.5, 0.0, 1.0, 1.0, 1000.0, 2.0, 2, {{0.0, 6.0, 0.0, 3.0}}, 0.0, k);
            double t = 0.0;
            S.run(B, t, 8.0);
            int navoid = 0;
            for(const auto &r : S.rec)
            navoid += (r.mode==1);
            check(navoid>0 && S.wmin>0.1, "avoidance with k "+std::to_string(k)+": "+std::to_string(navoid)+" avoiding decisions, closest approach of the body to the wall "+std::to_string(S.wmin)+" m (> 0.1)");
        }
    }

    // 3f. a body that is still accelerating when the brain starts (speed time 5 s instead of 0.8 s, as the
    // 3D salmon): the speed of the gait from the track, no headwind at the start
    {
        swimmer S; S.tau_true = 5.0;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 9.0, 0.0, 3.0}});
        double t = 0.0, cmax = 0.0;
        while(t<4.0)
        {
            S.run(B, t, t + 0.25);
            if(t>2.4)
            cmax = std::max(cmax, std::hypot(B.last().cx, B.last().cz));
        }
        check(cmax<0.1, "accelerating body: no current at the start (2.5-4 s), |c| at most "+std::to_string(cmax)+" m/s");
    }

    // 3g. a body that keeps its speed for seconds when its gait slows (falling with 4.5 s, as the 3D salmon,
    // validation 17; stride 0.15 L, U_des 0.2 m/s), a target 3 m ahead in still water: the brain lowers the
    // frequency on the approach. With X 201 0.8 4.5 no current; with the default 0.8 s a false tailwind
    for(int body=0; body<2; ++body)
    {
        swimmer S; S.s_true = 0.15; S.tau_down = 4.5;
        const std::vector<sixdof_brain::target_point> tp = {{0.0, 4.6, 0.0, 3.0}};
        sixdof_brain B = body ? brain(0.2, 1.5, tp, 0.15, 0.0, 1.0, 0.8, 4.5) : brain(0.2, 1.5, tp, 0.15);
        double t = 0.0, cmax = 0.0;
        while(t<20.0)
        {
            S.run(B, t, t + 0.25);
            if(t>3.0)
            cmax = std::max(cmax, std::hypot(B.last().cx, B.last().cz));
        }
        double mx;
        const double md = mean_dist(S, 15.0, [](double){return std::array<double,2>{4.6, 3.0};}, &mx);
        if(body)
        {
            check(cmax<0.02, "X 201 0.8 4.5: no current on the approach, |c| at most "+std::to_string(cmax)+" m/s");
            check(md<0.3 && mx<0.5, "X 201 0.8 4.5: at the target after 15 s, mean distance "+std::to_string(md)+" m, max "+std::to_string(mx));
        }
        else
        check(cmax>0.05, "falling with 4.5 s without X 201: a false tailwind "+std::to_string(cmax)+" m/s");
    }

    // 3h. the station in still water does not hinge on the start (validation 20): a body that coasts long (11 s,
    // the 2D swimmer) and brakes when bent (C 3.5 1/m, validation 18); with the brain starting at 1, 1.5 or 2 s
    // and the fish 1.9, 1.7 or 2.1 m before the station it holds the station, and a fish gliding or braking
    // with the station behind does not beat its tail again within twice the burst distance (0.5 L): the bent
    // body turns it back first (a beat with the station behind costs a turn-round of 1.5 L; the brain of
    // 0024: such a beat and a loop out to 1.29 m)
    {
        int nback = 0;
        double mxall = 0.0, mdall = 0.0;
        for(double ts0 : {1.0, 1.5, 2.0})
        for(double x0 : {1.6, 1.8, 1.4})
        {
            swimmer S;
            S.x = x0;
            S.tau_glide = 11.0;
            S.C_brake = 3.5;
            sixdof_brain B(0.5, 1.0, 0.0, 1.5, 1.0, 1.0, 1000.0, ts0, 2, {{0.0, 3.5, 0.0, 3.0}}, 0.0, 0.0, 0.0, 0.0);
            double t = 0.0, mx;
            S.run(B, t, 25.0);
            mdall = std::max(mdall, mean_dist(S, 12.0, [](double){return std::array<double,2>{3.5, 3.0};}, &mx));
            mxall = std::max(mxall, mx);
            for(size_t k=1; k<S.rec.size(); ++k)
            if((S.rec[k-1].mode==5 || S.rec[k-1].mode==6) && S.rec[k].mode==0 && std::fabs(S.rec[k].psi)>2.0944 && S.rec[k].dist<1.0)
            ++nback;
        }
        check(nback==0, "still water station, 3 starts x 3 distances: no beat with the station behind within 2 x 0.5 L, with it more than 120 deg off the heading ("+std::to_string(nback)+")");
        check(mdall<0.6 && mxall<0.7, "still water station, 3 starts x 3 distances: largest mean distance after 12 s "+std::to_string(mdall)+" m, largest "+std::to_string(mxall)+" m");
    }

    // 3i. a current that starts while the fish glides at its station in still water (validation 22): a coasting
    // body does not move backwards through the water, so the drift is a current at least as large; the brain
    // reads it while it still glides (before: the glide stopped the estimate, it read none)
    {
        swimmer S;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 15.0);
        S.cx = -0.1*std::cos(S.h);          // against the heading of the gliding fish
        S.cz = -0.1*std::sin(S.h);
        double cg = 0.0;
        bool glided = false;
        while(t<20.0 - 1.0e-9)
        {
            S.run(B, t, t + 0.5);
            if(B.last().mode==5 && S.log.back().a==0.0)
            {
                glided = true;
                cg = std::max(cg, -(B.last().cx*std::cos(S.h) + B.last().cz*std::sin(S.h)));
            }
        }
        check(glided && cg>0.05, "current from the drift of a glide: "+std::to_string(cg)+" m/s read against the heading while gliding (true 0.1)");
    }

    // 3j. a body whose speed follows its gait over 0.8 tail beats (the 2D swimmer, validation 23: 2.7 s at 0.3 Hz),
    // started 0.4 m downstream of its station in 0.2 m/s and facing it: with X 202 0.8 0.8 the brain reads the
    // current and holds the station closer than with the times of X 201 (0.8 s)
    {
        double cr[2], md[2];
        for(int k=0; k<2; ++k)
        {
            swimmer S; S.cx = 0.2; S.x = 3.9; S.h = 3.14159265358979323846; S.nb_true = 0.8;
            sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}}, 0.0, 0.0, 1.0, 0.0, 0.0, k==0 ? 0.8 : 0.0);
            double t = 0.0;
            S.run(B, t, 25.0);
            cr[k] = B.last().cx;
            md[k] = mean_dist(S, 12.0, [](double){return std::array<double,2>{3.5, 3.0};});
        }
        check(std::fabs(cr[0] - 0.2)<0.03 && md[0]<0.2 && md[0]<md[1], "X 202 0.8 0.8: current "+std::to_string(cr[0])+" m/s (0.2), station mean distance "+std::to_string(md[0])+" m (X 201 0.8 s: "+std::to_string(md[1])+" m)");
    }

    // 3k. a body that knows its stride (X 200 s0 0.52, X 203 0.05; validation 24): a swimmer of stride 0.52 L that
    // follows its gait over 0.8 tail beats holds a station in 0.3 m/s; the brain keeps its stride within 0.02 of
    // 0.52 the whole time and reads the current within 0.02
    {
        swimmer S; S.cx = 0.3; S.nb_true = 0.8; S.s_true = 0.52;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}}, 0.52, 0.0, 1.0, 0.0, 0.0, 0.0, 0.05);
        double t = 0.0, ds = 0.0;
        for(double te=2.5; te<=30.0; te+=0.5)
        {
            S.run(B, t, te);
            ds = std::max(ds, std::fabs(B.last().s - 0.52));
        }
        check(ds<0.02 && std::fabs(B.last().cx - 0.3)<0.02, "X 203 0.05: the stride within "+std::to_string(ds)+" of 0.52, current "+std::to_string(B.last().cx)+" m/s (0.3)");
    }

    // 3l. the start in a current (validation 25): the body at rest over the ground at t = 0, 0.4 m below its station
    // and facing it in 0.2 m/s, the water passing it decaying with 2 s, its speed following the gait over 0.8 tail
    // beats; with X 202 the brain models the start (the speed from rest over the ramp, the water passing the body)
    // and reads at least 0.15 m/s by 4 s; from the track of the first interval (X 201, no current assumed) less
    // than 0.1
    {
        double c4[2];
        for(int k=0; k<2; ++k)
        {
            swimmer S; S.cx = 0.2; S.x = 3.9; S.h = 3.14159265358979323846; S.nb_true = 0.8; S.s_true = 0.52; S.rest_tc = 2.0;
            // the brain from the end of the ramp (1 s, as REEF3D starts it since patch 0027)
            sixdof_brain B(0.5, 1.0, 0.0, 1.5, 1.0, 1.0, 1000.0, 1.0, 2, {{0.0, 3.5, 0.0, 3.0}}, 0.52, 0.0, 0.0, 0.0,
                           k==0 ? 0.8 : 0.0, k==0 ? 0.8 : 0.0, 0.05);
            double t = 0.0;
            S.run(B, t, 4.0);
            c4[k] = B.last().cx;
        }
        check(c4[0]>0.15 && c4[0]<0.23 && c4[1]<0.1, "the start at rest in 0.2 m/s: current at 4 s "+std::to_string(c4[0])+" m/s with X 202 ("+std::to_string(c4[1])+" from the first interval)");
    }

    // 3m. a body that coasts long (10 s, as the 3D salmon at L/80, validation 26), at rest over the ground at t = 0 in
    // 0.2 m/s, 0.4 m below its station: with its coasting time (X 204 10) the start model of X 202 lets the water that
    // passed the body decay as slowly as it does, and reads more of the current by 4 s than with the prior of 2 s
    // (the kinematic swimmer turns and glides at the start, so only the difference is checked)
    {
        double c4[2];
        for(int k=0; k<2; ++k)
        {
            swimmer S; S.cx = 0.2; S.x = 3.9; S.h = 3.14159265358979323846; S.nb_true = 0.8; S.s_true = 0.52; S.rest_tc = 10.0;
            sixdof_brain B(0.5, 1.0, 0.0, 1.5, 1.0, 1.0, 1000.0, 1.0, 2, {{0.0, 3.5, 0.0, 3.0}}, 0.52, 0.0, 0.0, 0.0,
                           0.8, 0.8, 0.05, k==0 ? 10.0 : 0.0);
            double t = 0.0;
            S.run(B, t, 4.0);
            c4[k] = B.last().cx;
        }
        check(c4[0]>c4[1] + 0.03, "a long coast (10 s) at rest in 0.2 m/s: current at 4 s "+std::to_string(c4[0])+" m/s with X 204 10 ("+std::to_string(c4[1])+" with the prior of 2 s)");
    }

    // 3n. the units of the brain (patch 0035): a body of 0.2 m at 4 Hz, 0.4 L below its station in a current of
    // 0.2 L f0, makes the decisions of the body of 1 m at 1 Hz in its own units (the swimmer scaled alike: its
    // stride, its times in tail beats); the same track in L against t f0 and the station held as well
    {
        std::vector<std::array<double,4> > tr[2];
        double mdl[2];
        for(int c=0; c<2; ++c)
        {
            const double Ls = c==0 ? 1.0 : 0.2, fs = c==0 ? 1.0 : 4.0;
            swimmer S; S.Ls = Ls; S.fs = fs; S.tau_true = 0.8/fs; S.tau_glide = 2.5/fs; S.g[0] = S.gt[0] = fs;
            for(int k=0; k<3; ++k)
            S.ts[k] = 0.25/fs;
            S.x = 3.9*Ls; S.z = 3.0*Ls; S.h = 3.14159265358979323846; S.cx = 0.2*Ls*fs;
            sixdof_brain B(0.5*Ls*fs, 1.0, 0.0, 1.5, fs, Ls, 1000.0, 2.0/fs, 2, {{0.0, 3.5*Ls, 0.0, 3.0*Ls}});
            double t = 0.0;
            S.run(B, t, 15.0/fs, 0.01/fs);
            tr[c] = S.track;
            mdl[c] = mean_dist(S, 8.0/fs, [Ls](double) {return std::array<double,2>{3.5*Ls, 3.0*Ls};})/Ls;
        }
        double dmax = 0.0;
        for(size_t k=0; k<std::min(tr[0].size(), tr[1].size()); ++k)
        dmax = std::max(dmax, std::max(std::fabs(tr[0][k][1] - tr[1][k][1]/0.2), std::fabs(tr[0][k][2] - tr[1][k][2]/0.2)));
        check(tr[0].size()==tr[1].size() && dmax<1.0e-6 && std::fabs(mdl[0] - mdl[1])<1.0e-6,
              "units: a body of 0.2 m at 4 Hz against 1 m at 1 Hz in a current of 0.2 L f0: largest difference of the tracks "+std::to_string(dmax)+" L, mean distance to the station "+std::to_string(mdl[1])+" L ("+std::to_string(mdl[0])+" L)");
    }

    // 3o. B1 (patch 0039): the speed through the water from the head probes of the lateral line. (i) The body of 3k
    // (stride 0.52 L, its speed following the gait over 0.8 tail beats) at its station in 0.3 m/s, with the default
    // prior of the stride (0.5, spread 0.3 s0) and no X 203: with the probes the brain finds the stride within 0.02
    // and the current within 0.02 from 10 s; without them it trades the stride for the current (validation 24).
    {
        double ds[2], dc[2];
        for(int k=0; k<2; ++k)
        {
            swimmer S; S.cx = 0.3; S.nb_true = 0.8; S.s_true = 0.52; S.probes = (k==0);
            sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}}, 0.0, 0.0, 1.0, 0.0, 0.0, 0.8);
            double t = 0.0;
            ds[k] = dc[k] = 0.0;
            for(double te=2.5; te<=30.0; te+=0.5)
            {
                S.run(B, t, te);
                if(te>=10.0)
                {
                    ds[k] = std::max(ds[k], std::fabs(B.last().s - 0.52));
                    dc[k] = std::max(dc[k], std::fabs(B.last().cx - 0.3));
                }
            }
        }
        check(ds[0]<0.02 && dc[0]<0.005 && dc[1]>2.0*dc[0], "B1 stride without X 203: with the probes within "+std::to_string(ds[0])+" of 0.52, current within "+std::to_string(dc[0])+" m/s (without: "+std::to_string(ds[1])+", "+std::to_string(dc[1])+")");
    }
    // (ii) a body that slips across its axis at 0.1 of its speed through the water (as the 2D swimmer, validation 28),
    // in still water after a target that circles at 0.3 m/s on a radius of 1.5 m (the body turns all the time): with
    // the probes the brain learns the slip and reads less current than without them, where it reads the slip as one
    {
        double cm[2], beta = 0.0;
        std::vector<sixdof_brain::target_point> tp;
        for(int k=0; k<=40; ++k)
        {
            const double ph = 0.2*k;
            tp.push_back({double(k), 5.0 + 1.5*std::cos(ph), 0.0, 3.0 + 1.5*std::sin(ph)});
        }
        for(int k=0; k<2; ++k)
        {
            swimmer S; S.slip_true = -0.1; S.probes = (k==0);
            sixdof_brain B = brain(0.5, 1.5, tp);
            double t = 0.0, sum = 0.0;
            int n = 0;
            for(double te=2.5; te<=40.0; te+=0.5)
            {
                S.run(B, t, te);
                if(te>=15.0)
                {
                    sum += std::hypot(B.last().cx, B.last().cz);
                    ++n;
                }
            }
            cm[k] = sum/n;
            if(k==0)
            beta = B.perceived().slip;
        }
        check(cm[0]<0.5*cm[1] && std::fabs(beta + 0.1)<0.03, "B1 slip -0.1 in still water, turning: mean current read after 15 s "+std::to_string(cm[0])+" m/s with the probes (slip learnt "+std::to_string(beta)+"), "+std::to_string(cm[1])+" without");
    }
    // (iii) the start at rest in 0.2 m/s of 3l (the water passing the body decaying with 2 s) without X 202: the probes
    // feel the water passing from the start, and the brain reads at least 0.15 m/s by 4 s (from the track alone, 3l:
    // less than 0.1)
    {
        swimmer S; S.cx = 0.2; S.x = 3.9; S.h = 3.14159265358979323846; S.nb_true = 0.8; S.s_true = 0.52; S.rest_tc = 2.0; S.probes = true;
        sixdof_brain B(0.5, 1.0, 0.0, 1.5, 1.0, 1.0, 1000.0, 1.0, 2, {{0.0, 3.5, 0.0, 3.0}}, 0.52, 0.0, 0.0, 0.0, 0.0, 0.0, 0.05);
        double t = 0.0;
        S.run(B, t, 4.0);
        check(B.last().cx>0.15 && B.last().cx<0.25, "B1 the start at rest in 0.2 m/s without X 202: current at 4 s "+std::to_string(B.last().cx)+" m/s");
    }

    // 3p. (patch 0041) the drag law of the glide, X 209 (dU/dt = -C U|U|/L): the coefficient that takes u0 to u1 in dt
    // gives back u1 (C 0.2-1, dt 0.5-2 T); the distance of the glide to the slowest swimming speed is that of the
    // integrated law, and the coasting distance of the brain that of the law turning linear below it, to rest; the
    // exponential glide is as before (the coasting time from the slowing down, u0 tau)
    {
        double ei = 0.0, ed = 0.0;
        for(double cd : {0.2, 0.46, 1.0})
        for(double dt : {0.5, 2.0})
        {
            const double u0 = 0.55, u1 = sixdof_brain::glide_speed(u0, dt, cd, true, 1.0);
            ei = std::max(ei, std::fabs(sixdof_brain::glide_learn(u0, u1, dt, true, 1.0, 1.0, 0.46)/cd - 1.0));
            // the distance to 0.17 m/s, integrated
            double u = u0, x = 0.0;
            const double h = 1.0e-4;
            while(u>0.17)
            {
                const double um = u - 0.5*h*cd*u*u;
                x += h*um;
                u -= h*cd*um*um;
            }
            ed = std::max(ed, std::fabs(sixdof_brain::glide_dist(u0, 0.17, cd, true, 1.0) - x));
            // to rest with dU/dt = -C U (U + 0.17)
            u = u0; x = 0.0;
            while(u>1.0e-7)
            {
                const double um = u - 0.5*h*cd*u*(u + 0.17);
                x += h*um;
                u -= h*cd*um*(um + 0.17);
            }
            ed = std::max(ed, std::fabs(sixdof_brain::glide_reach(u0, 0.17, cd, 1.0) - x));
        }
        const double ue = sixdof_brain::glide_speed(0.55, 1.5, 7.0, false, 1.0);
        const bool e0 = sixdof_brain::glide_dist(0.55, 0.0, 7.0, false, 1.0)==0.55*7.0 && ue==0.55*std::exp(-1.5/7.0) &&
                        sixdof_brain::glide_learn(0.55, ue, 1.5, false, 1.0, 1.0, 0.0)==std::min(30.0, std::max(0.5, 1.5/std::log(0.55/ue)));
        check(ei<1.0e-12 && ed<1.0e-3 && e0, "X 209: the drag coefficient from a glide gives back its speed (largest error "+std::to_string(ei)
              +"), the glide distances are those of the laws ("+std::to_string(ed)+" m); the exponential glide as before");
    }

    // 4. a moving target at 0.25 m/s across, after the fish reached it
    {
        swimmer S;
        std::vector<sixdof_brain::target_point> tp = {{0.0, 3.5, 0.0, 3.0}, {6.0, 3.5, 0.0, 3.0}, {20.0, 3.5, 0.0, 6.5}};
        sixdof_brain B = brain(0.35, 1.5, tp);
        double t = 0.0;
        S.run(B, t, 20.0);
        auto T = [](double t) {return std::array<double,2>{3.5, t<6.0 ? 3.0 : 3.0 + 0.25*(t - 6.0)};};
        double mx;
        const double md = mean_dist(S, 10.0, T, &mx);
        check(md<0.6, "moving target: mean distance "+std::to_string(md)+" m (max "+std::to_string(mx)+"), "+std::to_string(S.nesc)+" escapes");
    }

    // 5. escape: the own turns (th_esc 0.3, the signal of a turn at b = 1 is 0.5 q) are no escape, a
    // pulse of 3 q across the head is
    {
        swimmer S; S.cx = 0.2; S.stim_t = 15.0;
        sixdof_brain B = brain(0.5, 0.3, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 14.5);
        check(S.nesc==0, "lateral line: no escape from the own turns at th_esc 0.3 ("+std::to_string(S.nesc)+")");
        S.run(B, t, 16.0);
        check(S.nesc==1, "lateral line: one escape on the stimulus ("+std::to_string(S.nesc)+")");
    }

    // 5b. a short stimulus (patch 0036): a pulse of 3 q across the head for 0.05 s (a tenth of the pulse of 5); the
    // escape, tested every step on the last 0.1 T (above 2 th_esc), takes it within 0.1 s of its start, once (at the decisions on the
    // mean over half a tail beat it was diluted below th_esc 0.3 and missed); the same for a body of 0.2 m at 4 Hz
    // with the pulse of 0.0125 s
    for(int c=0; c<2; ++c)
    {
        const double Ls = c==0 ? 1.0 : 0.2, fs = c==0 ? 1.0 : 4.0;
        swimmer S; S.Ls = Ls; S.fs = fs; S.tau_true = 0.8/fs; S.tau_glide = 2.5/fs; S.g[0] = S.gt[0] = fs;
        for(int k=0; k<3; ++k)
        S.ts[k] = 0.25/fs;
        S.cx = 0.2*Ls*fs; S.stim_t = 15.025/fs; S.stim_w = 0.05/fs; S.stim_a = 3.0;
        sixdof_brain B(0.5*Ls*fs, 1.0, 0.0, 0.3, fs, Ls, 1000.0, 2.0/fs, 2, {{0.0, 3.5*Ls, 0.0, 3.0*Ls}});
        double t = 0.0;
        S.run(B, t, 17.0/fs, 0.01/fs);
        double tesc = -1.0;
        for(const auto &r : S.rec)
        if(r.mode==2 && tesc<0.0)
        tesc = r.t;
        check(S.nesc==1 && tesc>=15.0/fs && tesc<=15.1/fs + 1.0e-9, "a short stimulus (L "+std::to_string(Ls)+" m, f0 "+std::to_string(fs)+" Hz): "+std::to_string(S.nesc)+" escape, "+std::to_string((tesc - 15.0/fs)*1000.0)+" ms after its start (within 0.1 T)");
    }

    // 5b. hearing (W 60): at a station in a current, a source 6 m upstream sounds from 20 s to 24 s: infrasound of
    // 0.03 m/s2 drives the fish away downstream and it comes back; a sound of 1 m/s2 at 20-380 Hz it only hears (the third run: silent)
    {
        double away[3], back[3], hi = 0.0, xe[3];
        int nfl[3] = {0, 0, 0};
        for(int c=0; c<3; ++c)
        {
            swimmer S; S.cx = 0.1; S.x = 6.0;
            sixdof_brain B = brain(0.5, 0.0, {{0.0, 6.0, 0.0, 3.0}});
            B.set_ear(0.01, 0.0);
            S.cue = [&](sixdof_brain &b, const swimmer &q, double t)
            {
                const Eigen::Vector3d d = Eigen::Vector3d(q.x, 0.0, q.z - 3.0).normalized();
                const bool on = t>20.0 && t<24.0;
                b.hear(on && c==0 ? 0.03 : 0.0, on && c==1 ? 1.0 : 0.0, on ? d : Eigen::Vector3d::Zero());
            };
            double t = 0.0;
            S.run(B, t, 60.0);
            away[c] = 0.0; back[c] = 0.0; xe[c] = S.x + S.z;
            for(const auto &p : S.track)
            {
                if(p[0]>20.0 && p[0]<35.0) away[c] = std::max(away[c], p[1] - 6.0);
                if(p[0]>50.0) back[c] = std::max(back[c], std::hypot(p[1] - 6.0, p[2] - 3.0));
            }
            for(const auto &r : S.rec)
            {
                if(r.mode==7) ++nfl[c];
                hi = std::max(hi, r.hhi);
            }
        }
        check(away[0]>2.5 && nfl[0]>8 && back[0]<0.6, "hearing: from an infrasound of 0.03 m/s2 it flees "+std::to_string(away[0])+" m away from the source and is back at its station ("+std::to_string(back[0])+" m)");
        check(nfl[1]==0 && hi==1.0 && xe[1]==xe[2], "hearing: a sound of 1 m/s2 in 20-380 Hz is heard and not fled from (the track of a silent run, bitwise)");
    }

    // 5c. smell (X 212): a plume from a source at (0, 3) in a current of 0.2 m/s along x, its width 0.15 x^0.5 + 0.1, its
    // centre meandering by 0.4 m; the fish starts 14 m downstream and 1.5 m to its side with no target: it casts,
    // finds the plume and swims up it to the source; the same without a scent
    {
        auto plume = [](double x, double z, double t, double mea)
        {
            if(x<=0.05) return 0.0;
            const double sg = 0.15*std::sqrt(x) + 0.1, zc = 3.0 + mea*std::sin(0.35*(x - 0.2*t))*std::min(1.0, x/4.0);
            return 0.1/sg*std::exp(-0.5*std::pow((z - zc)/sg, 2.0));
        };
        for(int c=0; c<2; ++c)
        {
            int found = 0;
            double tm = 0.0, off = 0.0;
            int no = 0;
            for(int k=0; k<8; ++k)
            {
                swimmer S; S.cx = 0.2; S.x = 14.0; S.z = 3.0 + (k%2 ? 1.0 : -1.0)*(0.5 + 0.25*k); S.h = pi_ + 0.3*(k - 4); S.probes = true;
                sixdof_brain B = brain(0.5, 0.0, {}, 0.0, 0.0, 1.0);
                B.set_nose(0.02);
                double tf = -1.0;
                S.cue = [&](sixdof_brain &b, const swimmer &q, double t)
                {
                    // the nostrils, 0.06 L to both sides of the snout
                    const double ex = std::cos(q.h), ez = std::sin(q.h), hx = q.x + 0.52*ex, hz = q.z + 0.52*ez;
                    double cp = plume(hx - 0.06*ez, hz + 0.06*ex, t, 0.4), cm = plume(hx + 0.06*ez, hz - 0.06*ex, t, 0.4);
                    if(c==1) {cp = cm = 0.0;}
                    b.smell(0.1, cp, cm);
                    if(tf<0.0 && std::hypot(q.x, q.z - 3.0)<0.75) tf = t;
                    if(tf<0.0 && t>30.0) {off += std::fabs(q.z - 3.0); ++no;}
                };
                double t = 0.0;
                S.run(B, t, 120.0);
                if(tf>0.0) {++found; tm += tf;}
            }
            if(c==0) check(found>=7, "smell: "+std::to_string(found)+" of 8 fish swim up the meandering plume to its source, 14 m, in "+std::to_string(found>0 ? tm/found : 0.0)+" s on average");
            else check(found<=1, "smell: without a scent "+std::to_string(found)+" of 8 pass the source by chance");
        }
        // a restart while it casts
        swimmer S; S.cx = 0.2; S.x = 14.0; S.z = 5.0; S.h = pi_;
        auto cue = [&](sixdof_brain &b, const swimmer &q, double t) {const double y = plume(q.x, q.z, t, 0.4); b.smell(0.1, y, 0.9*y);};
        S.cue = cue;
        sixdof_brain B = brain(0.5, 0.0, {}); B.set_nose(0.02);
        double t = 0.0;
        S.run(B, t, 21.3);
        std::vector<double> v;
        B.ckpt_state(v);
        swimmer S2 = S;
        sixdof_brain B2 = brain(0.5, 0.0, {}); B2.set_nose(0.02);
        const bool rd = B2.ckpt_restore(v);
        double t2 = t;
        S.run(B, t, 50.0); S2.run(B2, t2, 50.0);
        check(rd && S.x==S2.x && S.z==S2.z, "smell: a restart while it casts continues bitwise");
    }

    // 5c2. walls (patch 0064): scent everywhere in a current of 0.2 m/s along x, so that the fish swims upstream, vision 0.8 L.
    // A wall across the channel with a gap of 0.4 L: the fish swims through it. A wall from the bank, skewed against the current (74 deg),
    // its end 3.5 L away: the fish leaves the corner and swims round the end. A restart while it searches
    // A pocket 1 L deep and 3 L wide at the bank (patch 0065): most fish get out, though they circle in it
    for(int c=0; c<3; ++c)
    {
        const std::vector<std::array<double,4> > W = (c==2)
            ? std::vector<std::array<double,4> >{{-20.0, 0.0, 30.0, 0.0}, {-20.0, 6.0, 30.0, 6.0}, {5.0, 0.0, 5.0, 3.0}, {5.0, 3.0, 6.0, 3.0}} : (c==0)
            ? std::vector<std::array<double,4> >{{-20.0, 0.0, 30.0, 0.0}, {-20.0, 6.0, 30.0, 6.0}, {5.0, 0.0, 5.0, 2.8}, {5.0, 3.2, 5.0, 6.0}}
            : std::vector<std::array<double,4> >{{-20.0, 0.0, 30.0, 0.0}, {-20.0, 6.0, 30.0, 6.0}, {5.0, 0.0, 6.0, 3.5}};
        auto smells = [](sixdof_brain &b, const swimmer &, double) {b.smell(0.1, 0.1, 0.1);};
        int through = 0;
        double tm = 0.0, stay = 0.0;
        bool same = true, searched = false;
        for(int k=0; k<8; ++k)
        {
            swimmer S; S.cx = 0.2; S.x = 8.0; S.z = (c==0) ? 2.65 + 0.1*k : 0.6 + 0.1*k; S.h = pi_ + 0.1*(k - 4); S.probes = true;
            S.seg = W;
            S.cue = smells;
            sixdof_brain B(0.5, 1.0, 0.8, 0.0, 1.0, 1.0, 1000.0, 2.0, 2, {});
            B.set_nose(0.02);
            double t = 0.0, tf = -1.0;
            while(t<120.0 && tf<0.0)
            {
                S.run(B, t, t + 0.05);
                if(S.x<4.0)
                tf = t;
                // the restart, in the first search
                if(!searched && B.last().mode==11)
                {
                    searched = true;
                    std::vector<double> v;
                    B.ckpt_state(v);
                    swimmer S2 = S, S3 = S;
                    sixdof_brain B2(0.5, 1.0, 0.8, 0.0, 1.0, 1.0, 1000.0, 2.0, 2, {}), B3 = B;
                    B2.set_nose(0.02);
                    same = B2.ckpt_restore(v);
                    double t2 = t, t3 = t;
                    S2.run(B2, t2, t + 20.0); S3.run(B3, t3, t + 20.0);
                    same = same && S2.x==S3.x && S2.z==S3.z;
                }
            }
            if(tf>0.0) {++through; tm += tf;}
            // the longest time within 0.5 L of a place, at a wall
            for(size_t i=0; i<S.track.size(); i+=20)
            {
                size_t j = i;
                while(j<S.track.size() && std::hypot(S.track[j][1] - S.track[i][1], S.track[j][2] - S.track[i][2])<0.5)
                ++j;
                stay = std::max(stay, 0.01*(j - i));
            }
        }
        const std::string n = std::to_string(through)+" of 8 fish in "+std::to_string(through>0 ? tm/through : 0.0)+" s on average, at one place at most "+std::to_string(stay)+" s";
        if(c==0) check(through==8 && stay<15.0, "a gap of 0.4 L in a wall across the current: through it "+n);
        else if(c==2) check(through>=5 && stay<15.0 && searched && same, "a pocket 1 L deep and 3 L wide: out of it and round the end "+n+", the restart while it searches bitwise");
        else
        {
            check(through==8 && stay<15.0, "the corner between a skewed wall and the bank: out of it and round the end "+n);
            check(searched && same, "a restart while it searches along the wall continues bitwise");
        }
    }

    // 5c3. a flight beside a wall (patch 0064): a sound from ahead 2 s after the start, a wall through (4.4, 3) at 150 deg to the path,
    // vision 1.5 L: turning round the fish still swerves from the wall (with the rule for gaps also here it swam through it)
    {
        swimmer S; S.probes = true;
        S.wx = 4.4; S.wz = 3.0; S.wnx = std::sin(150.0*pi_/180.0); S.wnz = -std::cos(150.0*pi_/180.0);
        sixdof_brain B(0.5, 1.0, 1.5, 0.0, 1.0, 1.0, 1000.0, 2.0, 2, {});
        B.set_ear(0.01, 0.0);
        S.cue = [](sixdof_brain &b, const swimmer &, double t) {b.hear(t>2.0 ? 0.03 : 0.0, 0.0, Eigen::Vector3d(-1.0, 0.0, 0.0));};
        double t = 0.0;
        S.run(B, t, 12.0);
        int nfl = 0;
        for(const auto &r : S.rec)
        nfl += (r.mode==7);
        check(nfl>5 && S.wmin>0.03, "a flight that starts beside a wall: the body stays "+std::to_string(S.wmin)+" m clear of it ("+std::to_string(nfl)+" decisions in flight)");
    }

    // 5d. a learnt goal (X 213): the network with weights set by hand to swim against the current that the brain reads
    // (the turn in proportion to the angle upstream), its file, a restart while it learns, the learning itself
    {
        std::vector<double> g(sixdof_brain_net::n_genes, 0.0), g2;
        const int nx = sixdof_brain_net::nx, nh = sixdof_brain_net::nh;
        g[0*nx + 5] = -2.0;                              // neuron 0: the current across the axis (upstream is on the other side)
        g[1*nx + 4] = 2.0;                               // neuron 1: the current along it (from behind: turn round)
        double *C = &g[nh*nx + nh*nh];
        C[0] = 1.9; C[1] = 0.16;
        C[(nh + 1) + nh] = -0.3;                         // the speed
        const std::string fn = "/tmp/fish_brain_test.dat";
        std::string msg;
        const bool io = sixdof_brain_net::write(fn, g, "a test") && sixdof_brain_net::read(fn, g2, msg);
        check(io && g==g2, "a learnt goal: its file is read back to the bit");

        swimmer S; S.cx = 0.2; S.x = 0.0; S.h = 2.0; S.probes = true;
        sixdof_brain B = brain(0.5, 0.0, {}, 0.0, 0.0, 1.0);
        B.set_net(g, false, 1);
        double t = 0.0;
        S.run(B, t, 40.0);
        const double e = std::fabs(std::remainder(S.h - pi_, 2.0*pi_));
        check(e<0.2 && B.last().mode==10 && S.x<-3.0, "a learnt goal: weights for swimming upstream do it (heading "+std::to_string(e)+" rad off, x "+std::to_string(S.x)+" m)");

        // a restart in the middle of the learning
        g[sixdof_brain_net::n_weights] = 2.0; g[sixdof_brain_net::n_weights+1] = 1.0;
        auto make = [&]() {sixdof_brain b = brain(0.5, 0.0, {}, 0.0, 0.0, 1.0); b.set_nose(0.02); b.set_net(g, true, 7); return b;};
        auto cue = [&](sixdof_brain &b, const swimmer &q, double) {b.smell(0.1, 0.05*std::exp(-0.05*q.x), 0.05*std::exp(-0.05*q.x));};
        swimmer S1; S1.cx = 0.2; S1.x = 5.0; S1.h = 2.0; S1.cue = cue;
        sixdof_brain B1 = make();
        t = 0.0;
        S1.run(B1, t, 21.3);
        std::vector<double> v;
        B1.ckpt_state(v);
        swimmer S2 = S1;
        sixdof_brain B2 = make();
        const bool rd = B2.ckpt_restore(v);
        double t2 = t;
        S1.run(B1, t, 50.0); S2.run(B2, t2, 50.0);
        check(rd && S1.x==S2.x && S1.z==S2.z && B1.net().learnt()>0.0, "a learnt goal: a restart while it learns continues bitwise (the change of the weights "+std::to_string(B1.net().learnt())+")");

        // the learning alone: rewarded for the turn 0.5 rad, the outputs go there from 0
        std::vector<double> q(sixdof_brain_net::n_genes, 0.0);
        q[sixdof_brain_net::n_weights] = 0.0; q[sixdof_brain_net::n_weights+1] = 0.0; q[sixdof_brain_net::n_weights+2] = -8.0;
        sixdof_brain_net N; N.set(q, true, 3);
        double x[sixdof_brain_net::nx] = {}; x[nx-1] = 1.0;
        double tr = 0.0, sp = 0.0, rw = 0.0, m0 = 0.0, m1 = 0.0;
        for(int k=0; k<4000; ++k)
        {
            N.decide(x, rw, tr, sp);
            rw = -std::fabs(tr - 0.5);
            if(k>=3900) m1 += rw/100.0;
        }
        sixdof_brain_net M; M.set(q, false, 3);
        M.decide(x, 0.0, tr, sp);
        m0 = -std::fabs(tr - 0.5);
        check(m1>0.4*m0, "a learnt goal: rewarded for a turn of 0.5 rad it learns it (reward "+std::to_string(m0)+" without learning, "+std::to_string(m1)+" after 3900 decisions)");
    }

    // 6. restart: the brain from its checkpoint continues exactly
    {
        swimmer S; S.cx = 0.2;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 7.3);
        std::vector<double> v;
        B.ckpt_state(v);
        swimmer S2 = S;
        sixdof_brain B2 = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        check(B2.ckpt_restore(v), "restart: the checkpoint of the brain is read");
        double t2 = t;
        S.run(B, t, 15.0);
        S2.run(B2, t2, 15.0);
        bool same = S.log.size()==S2.log.size();
        for(size_t k=0; same && k<S.log.size(); ++k)
        same = S.log[k].f==S2.log[k].f && S.log[k].b==S2.log[k].b && S.log[k].t==S2.log[k].t;
        check(same && S.x==S2.x && S.z==S2.z, "restart: the same decisions and track, bitwise ("+std::to_string(S.log.size())+" decisions)");
        // a checkpoint of version 6 (patches 0031-0035) is still read: version 8 ends with the slip (wset, beta, 7
        // covariances) and the probe flows (their number, the values), version 7 before it with the window of the escape
        // (its number, the entries); after them the 4 values of version 9 (the flight from a sound) 15 of version
        // 10 (the smell), 7 of version 11 (the learnt goal, none) 20 of version 12 (stuck at a wall) and 46 of version 13 (its memory of places)
        v.resize(v.size() - 92);
        auto tail = [](const std::vector<double> &w) -> size_t
        {
            for(size_t m=w.size(); m-->56; )
            if(w[m]>=0.0 && w[m]==std::floor(w[m]) && m + 1 + size_t(w[m])==w.size())
            return m;
            return 0;
        };
        std::vector<double> v6;
        const size_t m8 = tail(v);
        if(m8>9)
        {
            std::vector<double> v7(v.begin(), v.begin()+m8-9);
            const size_t m7 = tail(v7);
            if(m7>0)
            {
                v6.assign(v7.begin(), v7.begin()+m7);
                v6[0] = 6.0;
            }
        }
        sixdof_brain B3 = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        check(v.front()==13.0 && !v6.empty() && B3.ckpt_restore(v6), "restart: a checkpoint of version 6 is still read (version 13 now)");
    }

    // 6c. restart in the start with X 202 (the water that passed the body at the start still felt)
    {
        swimmer S; S.cx = 0.2; S.x = 3.9; S.h = 3.14159265358979323846; S.nb_true = 0.8; S.rest_tc = 2.0;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}}, 0.0, 0.0, 1.0, 0.0, 0.0, 0.8, 0.05);
        double t = 0.0;
        S.run(B, t, 2.7);
        std::vector<double> v;
        B.ckpt_state(v);
        swimmer S2 = S;
        sixdof_brain B2 = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}}, 0.0, 0.0, 1.0, 0.0, 0.0, 0.8, 0.05);
        check(B2.ckpt_restore(v), "restart in the start (X 202): the checkpoint of the brain is read");
        double t2 = t;
        S.run(B, t, 10.0);
        S2.run(B2, t2, 10.0);
        bool same = S.log.size()==S2.log.size();
        for(size_t k=0; same && k<S.log.size(); ++k)
        same = S.log[k].f==S2.log[k].f && S.log[k].b==S2.log[k].b && S.log[k].t==S2.log[k].t;
        check(same && S.x==S2.x && S.z==S2.z, "restart in the start (X 202): the same decisions and track, bitwise");
    }

    // 6b. restart while gliding at a station in still water (the coasting time, the burst)
    {
        swimmer S;
        sixdof_brain B = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        double t = 0.0;
        S.run(B, t, 9.3);
        std::vector<double> v;
        B.ckpt_state(v);
        swimmer S2 = S;
        sixdof_brain B2 = brain(0.5, 1.5, {{0.0, 3.5, 0.0, 3.0}});
        check(B2.ckpt_restore(v), "restart at a station: the checkpoint of the brain is read");
        double t2 = t;
        S.run(B, t, 20.0);
        S2.run(B2, t2, 20.0);
        bool same = S.log.size()==S2.log.size();
        for(size_t k=0; same && k<S.log.size(); ++k)
        same = S.log[k].f==S2.log[k].f && S.log[k].a==S2.log[k].a && S.log[k].t==S2.log[k].t;
        check(same && S.x==S2.x && S.z==S2.z, "restart at a station: the same decisions and track, bitwise");
    }

    std::cout<<npass<<" passed, "<<nfail<<" failed"<<std::endl;
    return nfail>0 ? 1 : 0;
}
