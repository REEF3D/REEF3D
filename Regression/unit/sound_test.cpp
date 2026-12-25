// Standalone check of the underwater sound (W 60, src/sound_field.cpp): the acoustic solver and the ear of a fish,
// no REEF3D solver.
// Build:  mpicxx -O3 -std=c++17 -I../../src sound_test.cpp -o sound_test
// Run:    mpirun -n 1 ./sound_test; mpirun -n 2 ./sound_test       (the checksum of check 9 is the same on any ranks)
// Checks: a tone in the free field falls as 1/r and travels at c (3D), as 1/sqrt(r) in 2D; a pulse keeps its form;
// the matched layers at the sides swallows the sound; the free surface (Lloyd's mirror: the image source with the opposite
// sign); the sea bed (a fluid half space: the reflection at normal incidence, total reflection of a grazing wave); the
// Mach cone of a driven pile, asin(c/cp); the force of a structure as a dipole; the ear: a tone in its band, the
// direction away from the source; an exact restart; quiet water costs nothing.
// Architect: Hans Bihs
#include"../../src/sound_field.cpp"

#include<iostream>

static int nfail = 0, npass = 0, rk = 0;
static const double pi = 3.14159265358979323846;
static void check(bool ok, const std::string &w)
{
    (ok ? npass : nfail)++;
    if(rk==0) std::cout<<(ok ? "  ok    " : "  FAIL  ")<<w<<std::endl;
}
static std::string S(double x, int n = 3) {char b[50]; snprintf(b,50,"%.*f",n,x); return b;}

typedef sound_field::sample smp;
static sound_field::setup box(double x0, double x1, double y0, double y1, double z0, double z1, double dx)
{
    sound_field::setup s;
    s.x0 = x0; s.x1 = x1; s.y0 = y0; s.y1 = y1; s.z0 = z0; s.z1 = z1; s.dx = dx;
    return s;
}
static sound_field::source tone(double x, double y, double z, double f, double p1, double t1)
{
    sound_field::source s;
    s.type = 0; s.x = x; s.y = y; s.z = z; s.f = f; s.p1 = p1; s.t0 = 0.0; s.t1 = t1;
    return s;
}
static sound_field::source pulse(double x, double y, double z, double f, double p1)
{
    sound_field::source s = tone(x,y,z,f,p1,0.0);
    s.type = 1;
    return s;
}
// a trace at the time t (linear)
static double at(const std::vector<smp> &T, double t)
{
    for(size_t q=1; q<T.size(); ++q)
    if(T[q].t>=t) return T[q-1].p + (T[q].p - T[q-1].p)*(t - T[q-1].t)/(T[q].t - T[q-1].t);
    return T.empty() ? 0.0 : T.back().p;
}
static double ricker(double f, double t) {const double a = pi*f*(t - 1.0/f); return (t>0.0 && t<2.0/f) ? (1.0 - 2.0*a*a)*std::exp(-a*a) : 0.0;}
static double peak(const std::vector<smp> &T, double ta = 0.0, double tb = 1.0e9)
{
    double m = 0.0;
    for(const smp &s : T) if(s.t>=ta && s.t<=tb) m = std::max(m, std::fabs(s.p));
    return m;
}
// the relative rms difference of a trace from fn(t)
static double diff(const std::vector<smp> &T, const std::function<double(double)> &fn)
{
    double a = 0.0, b = 0.0;
    for(const smp &s : T) {const double e = fn(s.t); a += (s.p - e)*(s.p - e); b += e*e;}
    return std::sqrt(a/b);
}

// a sphere of the radius R at (x, 0, 0), triangles turned outwards
static sound_field::body sphere(double R, double x)
{
    sound_field::body b;
    const int n = 24;
    auto P = [&](int i, int j)
    {
        const double t = pi*i/n, p = pi*j/n;
        return std::array<double,3>{x + R*std::sin(t)*std::cos(p), R*std::sin(t)*std::sin(p), R*std::cos(t)};
    };
    auto add = [&](std::array<double,3> u, std::array<double,3> v, std::array<double,3> w)
    {
        for(const auto &q : {u,v,w}) b.tri.insert(b.tri.end(), q.begin(), q.end());
    };
    for(int i=0; i<n; ++i)
    for(int j=0; j<2*n; ++j)
    {
        if(i>0) add(P(i,j),P(i+1,j),P(i,j+1));
        if(i<n-1) add(P(i+1,j),P(i+1,j+1),P(i,j+1));
    }
    b.c[0] = x;
    return b;
}

int main(int argc, char **argv)
{
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD,&rk);
    const MPI_Comm W = MPI_COMM_WORLD;
    const double c = 1500.0;

    // 1. a pulse in the free field: p1/r at every range, the travel time r/c, its form; the particle velocity
    {
        sound_field F(W, box(-6,6,-6,6,-6,6,0.2), {pulse(0,0,0,400.0,1000.0)});
        int a = F.add_probe(3.0,0,0), b = F.add_probe(3.0,3.0,3.0), d = F.add_probe(0,0,5.5);
        F.advance(0.0,0.016);
        const double ra = 3.0, rb = std::sqrt(27.0), rd = 5.5;
        const double ea = diff(F.trace(a), [&](double t){return 1000.0/ra*ricker(400.0,t - ra/c);});
        const double eb = diff(F.trace(b), [&](double t){return 1000.0/rb*ricker(400.0,t - rb/c);});
        const double ed = diff(F.trace(d), [&](double t){return 1000.0/rd*ricker(400.0,t - rd/c);});
        check(ea<0.08 && eb<0.08 && ed<0.10, "free field, a 400 Hz pulse (19 cells per wavelength): p1/r at r - ct, rms differences "+S(ea)+", "+S(eb)+", "+S(ed));
        // far enough the particle velocity is p/(rho c), plus the near field int p dt/(rho r)
        double I = 0.0, m = 0.0, n = 0.0, tp = 0.0;
        for(const smp &s : F.trace(a))
        {
            I += (s.t - tp)*s.p; tp = s.t;
            const double v = s.p/(1000.0*c) + I/(1000.0*ra);
            m += (s.v[0] - v)*(s.v[0] - v); n += v*v;
        }
        check(std::sqrt(m/n)<0.08, "the particle velocity at 3 m: p/(rho c) and the near field, rms difference "+S(std::sqrt(m/n)));

        // the order of the scheme: half the cells, four times the error
        sound_field G(W, box(-4,4,-4,4,-4,4,0.1), {pulse(0,0,0,400.0,1000.0)});
        a = G.add_probe(3.0,0,0);
        G.advance(0.0,0.012);
        const double e2 = diff(G.trace(a), [&](double t){return 1000.0/ra*ricker(400.0,t - ra/c);});
        check(e2<0.4*ea, "half the cell size: rms difference "+S(ea,4)+" to "+S(e2,4));
    }

    // 2. the matched layers: the same pulse in a small and in a large box, the difference is what comes back
    {
        sound_field A(W, box(-3,3,-3,3,-3,3,0.2), {pulse(0,0,0,300.0,1000.0)}), B(W, box(-9,9,-9,9,-9,9,0.2), {pulse(0,0,0,300.0,1000.0)});
        int a = A.add_probe(2.5,2.5,0.5), b = B.add_probe(2.5,2.5,0.5);
        A.advance(0.0,0.016); B.advance(0.0,0.016);
        double m = 0.0;
        for(size_t q=0; q<A.trace(a).size(); ++q) m = std::max(m, std::fabs(A.trace(a)[q].p - B.trace(b)[q].p));
        const double r = m/peak(B.trace(b));
        check(r<0.02, "the matched layers: "+S(100.0*r,2)+" % of the peak comes back from the sides (a 300 Hz pulse, 12 cells)");
    }

    // 3. Lloyd's mirror: a tone below the free surface, the image with the opposite sign
    {
        sound_field::setup s = box(-5,13,-5,5,-9,0,0.2);
        s.surf = true; s.zs = 0.0;
        const double f = 300.0, w = 2.0*pi*f, d = 2.0;
        sound_field F(W, s, {tone(0,0,-d,f,1000.0,1.0)});
        std::vector<double> x = {4.0, 7.0, 10.0}, z = {-2.0, -4.0, -6.0};
        for(double a : x) for(double b : z) F.add_probe(a,0,b);
        F.advance(0.0,0.035);
        double em = 0.0, pm = 0.0;
        int n = 0;
        for(double a : x) for(double b : z)
        {
            const double r1 = std::hypot(a,b + d), r2 = std::hypot(a,b - d);
            const double re = std::cos(w/c*r1)/r1 - std::cos(w/c*r2)/r2, im = std::sin(w/c*r1)/r1 - std::sin(w/c*r2)/r2;
            const double p = 1000.0*std::hypot(re,im);
            em = std::max(em, std::fabs(peak(F.trace(n++),0.028) - p)); pm = std::max(pm,p);
        }
        check(em/pm<0.08, "the free surface (Lloyd's mirror, 300 Hz, 9 hydrophones to 10 m): largest difference "+S(100.0*em/pm,1)+" % of the largest pressure");
    }

    // 4. the sea bed: 2D, a plane-like front at normal incidence (rho c ratio), and a grazing wave below the critical angle
    {
        sound_field::setup s = box(-10,10,0,1,-10,6,0.1);
        s.twoD = true; s.bed = true; s.zb = -4.0; s.rhob = 1900.0; s.cb = 1650.0;
        // the source at 6 above the hydrophones' level: direct and reflected pulse apart in time
        sound_field F(W, s, {pulse(0,0,4.0,500.0,1000.0)});
        sound_field::setup s0 = s; s0.bed = false;
        sound_field G(W, s0, {pulse(0,0,4.0,500.0,1000.0)});
        int a = F.add_probe(0,0,0.0), b = G.add_probe(0,0,0.0), im = G.add_probe(0,0,-8.0);
        F.advance(0.0,0.016); G.advance(0.0,0.016);
        double m = 0.0;
        for(size_t q=0; q<F.trace(a).size(); ++q) m = std::max(m, std::fabs(F.trace(a)[q].p - at(G.trace(b),F.trace(a)[q].t)));
        // the image in the bed is 12 m from the hydrophone: the pulse there in the free field times R
        const double R = m/peak(G.trace(im)), Re = (1900.0*1650.0 - 1000.0*1500.0)/(1900.0*1650.0 + 1000.0*1500.0);
        check(std::fabs(R - Re)<0.04, "the sea bed (1900 kg/m3, 1650 m/s) at normal incidence: reflects "+S(R)+" (rho c: "+S(Re)+")");
    }
    {
        // grazing: at 15 deg to a bed with the critical angle 24.6 deg a plane wave comes back whole; of the round one of
        // this source at 24 m 0.80 (the exact solution: the integral over the horizontal wave number, over the pulse)
        sound_field::setup s = box(-4,28,0,1,-6,10,0.1);
        s.twoD = true; s.bed = true; s.zb = 0.0; s.rhob = 1900.0; s.cb = 1650.0;
        const double x = 24.0, h = 0.5*x*std::tan(15.0*pi/180.0);
        sound_field F(W, s, {pulse(0,0,h,500.0,1000.0)});
        sound_field::setup s0 = s; s0.bed = false; s0.z0 = -10.0;
        sound_field G(W, s0, {pulse(0,0,h,500.0,1000.0)});
        int a = F.add_probe(x,0,h), b = G.add_probe(x,0,h), im = G.add_probe(x,0,-h);
        F.advance(0.0,0.022); G.advance(0.0,0.022);
        double E = 0.0, E0 = 0.0;
        for(size_t q=0; q<F.trace(a).size(); ++q)
        {
            E += std::pow(F.trace(a)[q].p - at(G.trace(b),F.trace(a)[q].t),2.0);
            E0 += std::pow(at(G.trace(im),F.trace(a)[q].t),2.0);
        }
        check(std::fabs(std::sqrt(E/E0) - 0.80)<0.03, "the sea bed at 15 deg grazing (critical angle 24.6 deg): reflects "+S(std::sqrt(E/E0))+" (exact 0.80)");
    }

    // 5. the driven pile: the front at two hydrophones on a vertical line gives the angle of the Mach cone; its toe
    // well below, no surface
    {
        sound_field::setup s = box(-2,9,-3,3,-12,0,0.2);
        sound_field::source q;
        q.type = 2; q.x = q.y = 0.0; q.z0 = -12.0; q.z1 = 0.0; q.zh = 0.0; q.R = 0.38; q.w0 = 1.0e-4; q.tau = 0.004; q.cp = 5000.0; q.t0 = 0.0; q.dt = 1.0; q.n = 1;
        sound_field F(W, s, {q});
        const double z1 = -4.0, z2 = -7.0;
        int a = F.add_probe(4.0,0,z1), b = F.add_probe(4.0,0,z2);
        F.advance(0.0,0.007);
        auto arrive = [&](const std::vector<smp> &T)
        {
            const double m = peak(T);
            for(size_t q=1; q<T.size(); ++q)
            if(std::fabs(T[q].p)>0.5*m) return T[q-1].t + (T[q].t - T[q-1].t)*(0.5*m - std::fabs(T[q-1].p))/(std::fabs(T[q].p) - std::fabs(T[q-1].p));
            return 0.0;
        };
        const double slope = (arrive(F.trace(b)) - arrive(F.trace(a)))/(z1 - z2);        // 1/cp
        const double th = std::asin(std::min(1.0,c*slope))*180.0/pi, te = std::asin(c/5000.0)*180.0/pi;
        check(std::fabs(th - te)<1.0, "a driven pile: the front at "+S(th,1)+" deg (the Mach cone asin(c/cp) = "+S(te,1)+" deg), the peak at 4 m "+S(peak(F.trace(a))/1000.0,0)+" kPa");
        // the intensity of the front (its first ms) points down by the same angle
        double vx = 0.0, vz = 0.0;
        const double ta = arrive(F.trace(a));
        for(const smp &s : F.trace(a)) if(s.t<ta + 0.001) {vx += s.p*s.v[0]; vz += s.p*s.v[2];}
        check(std::fabs(std::atan2(-vz,vx)*180.0/pi - te)<4.0, "... the intensity of the front at 4 m points "+S(std::atan2(-vz,vx)*180.0/pi,1)+" deg down");
    }

    // 6. the force of a structure: a dipole, p = x/(4 pi r^2) (F'(t')/c + F/r) for a force along x
    {
        const double f = 100.0, w = 2.0*pi*f;
        sound_field::source q;
        q.type = 3; q.x = q.y = q.z = 0.0;
        for(int n=0; n<=8000; ++n) {const double t = n*0.00002; q.F.push_back({t, 1000.0*std::sin(w*t), 0.0, 0.0});}
        sound_field F(W, box(-5,5,-5,5,-5,5,0.25), {q});
        int a = F.add_probe(3.0,0,0), b = F.add_probe(3.0,3.0,0), d = F.add_probe(0,3.0,0);
        F.advance(0.0,0.06);
        auto amp = [&](double x, double r) {return 1000.0*x/r/(4.0*pi*r)*std::hypot(w/c, 1.0/r);};
        const double pa = peak(F.trace(a),0.045), pb = peak(F.trace(b),0.045), pd = peak(F.trace(d),0.045);
        check(std::fabs(pa/amp(3.0,3.0) - 1.0)<0.05 && std::fabs(pb/amp(3.0,std::sqrt(18.0)) - 1.0)<0.05 && pd<0.02*pa,
              "a force of 1 kN at 100 Hz: "+S(pa,2)+" Pa at 3 m along it ("+S(amp(3.0,3.0),2)+"), "+S(pb,2)+" at 45 deg ("+S(amp(3.0,std::sqrt(18.0)),2)+"), "+S(pd,2)+" across");
    }

    // 7. 2D: a tone from a line source, p1/sqrt(r)
    {
        sound_field::setup s = box(-3,12,0,1,-4,4,0.1);
        s.twoD = true;
        sound_field F(W, s, {tone(0,0,0,500.0,100.0,1.0)});
        int a = F.add_probe(4.0,0,0), b = F.add_probe(10.0,0,0);
        F.advance(0.0,0.02);
        const double pa = peak(F.trace(a),0.015), pb = peak(F.trace(b),0.015);
        check(std::fabs(pa*2.0/100.0 - 1.0)<0.04 && std::fabs(pb*std::sqrt(10.0)/100.0 - 1.0)<0.05, "2D: a tone falls as 1/sqrt(r): "+S(pa,1)+" Pa at 4 m (50), "+S(pb,1)+" at 10 m (31.6)");
    }

    // 8. the ear: a 10 Hz and a 150 Hz tone of the same particle acceleration, each in its band; the direction
    {
        for(double f : {10.0, 150.0})
        {
            const double w = 2.0*pi*f, r = 4.0, a = w*100.0/r/(1000.0)*std::hypot(1.0/c, 1.0/(w*r));   // |a| at 4 m of p1 = 100 Pa
            sound_field F(W, box(-3,6,-3,3,-3,3,0.5), {tone(0,0,0,f,100.0,10.0)});
            int e = F.add_probe(4.0*std::cos(0.5),4.0*std::sin(0.5),0);
            sound_ear E;
            double t = 0.0;
            for(int n=0; n<200; ++n)
            {
                F.advance(t, t + 0.4/f*0.1);
                t += 0.4/f*0.1;
                E.hear(F.trace(e));
                if(n==150) E.take();
            }
            sound_ear::heard h = E.take();
            const double ab = std::atan2(h.dir[1],h.dir[0]);
            const double own = (f<30.0) ? h.lo : h.hi, oth = (f<30.0) ? h.hi : h.lo;
            check(std::fabs(own/a - 1.0)<0.12 && oth<0.35*own && std::fabs(ab - 0.5)<0.1,
                  "the ear, "+S(f,0)+" Hz: "+S(1000.0*own,3)+" mm/s2 in its band ("+S(1000.0*a,3)+"), "+S(1000.0*oth,3)+" in the other; the sound goes to "+S(ab*180.0/pi,1)+" deg (28.6)");
        }
    }

    // 9. a restart in the middle of a blow; the same on any number of ranks (the trace is the same to rounding)
    {
        sound_field::setup s = box(-3,5,-3,3,-6,0,0.25);
        s.surf = true; s.bed = true; s.zb = -5.0;
        sound_field::source q;
        q.type = 2; q.z0 = -6.0; q.z1 = 0.0; q.zh = 3.0; q.R = 0.4; q.w0 = 1.0e-4; q.tau = 0.004; q.cp = 5000.0; q.dt = 0.5; q.n = 2; q.r = -0.5;
        sound_field A(W,s,{q}), B(W,s,{q});
        int a = A.add_probe(3.0,0.5,-2.0), b = B.add_probe(3.0,0.5,-2.0);
        A.advance(0.0,0.004); A.advance(0.004,0.008);
        std::vector<double> v;
        {
            sound_field C(W,s,{q});
            C.advance(0.0,0.004);
            C.state(v);
        }
        const bool ok = B.restore(v);
        B.advance(0.004,0.008);
        double m = 0.0, sum = 0.0;
        for(size_t n=0; n<A.trace(a).size(); ++n)
        {
            m = std::max(m, std::fabs(A.trace(a)[n].p - B.trace(b)[n].p));
            sum += A.trace(a)[n].p*A.trace(a)[n].p;
        }
        check(ok && m==0.0, "a restart within a blow: the same, largest difference "+S(m,1)+" Pa; checksum "+S(sum,1));

        // quiet between the blows: no steps there, sound again at the second one
        int nq = 0, n2 = 0;
        double t = 0.008;
        while(t<0.49) {const int n = A.advance(t, t + 0.01); if(t>0.3) nq += n; t += 0.01;}
        while(t<0.54) {n2 += A.advance(t, t + 0.01); t += 0.01;}
        check(nq==0 && n2>0, "between two blows the water is quiet and costs nothing ("+S(nq,0)+" steps), the second one sounds ("+S(n2,0)+" steps)");
    }

    // 10. a floating body, a sphere of 1 m: a tone behind it, beside it and close to its lee (the exact solution: the series
    // of spherical waves), rigid and soft
    {
        for(int kind : {1, 2})
        {
            const double f = 240.0, ex[2][3] = {{20.74, 14.46, 18.30}, {17.00, 6.72, 3.45}};
            sound_field F(W, box(-5,5,-5,5,-5,5,0.25), {tone(-4,0,0,f,100.0,1.0e9)});
            int id[3] = {F.add_probe(0,3,0), F.add_probe(3.0*std::sqrt(0.5),3.0*std::sqrt(0.5),0), F.add_probe(1.5,0,0)};
            double cs[3] = {}, sn[3] = {}, m = 0.0, e = 0.0;
            int nb = 0;
            const int n = 20;
            for(int q=0; q<10*n; ++q)
            {
                F.set_bodies({sphere(1.0,0.0)},kind);
                F.advance(q/(n*f), (q + 1)/(n*f));
                if(q>=7*n)
                for(int b=0; b<3; ++b)
                for(const smp &u : F.trace(id[b]))
                {
                    cs[b] += u.p*std::cos(2.0*pi*f*u.t);
                    sn[b] += u.p*std::sin(2.0*pi*f*u.t);
                    nb += (b==0);
                }
            }
            std::string w;
            for(int b=0; b<3; ++b)
            {
                const double p = 2.0*std::hypot(cs[b],sn[b])/nb;
                m = std::max(m, std::fabs(p - ex[kind-1][b]));
                e = std::max(e, ex[kind-1][b]);
                w += " " + S(p,1) + " (" + S(ex[kind-1][b],1) + ")";
            }
            check(m<0.05*e, std::string(kind==1 ? "a rigid" : "a soft")+" floating sphere in a 240 Hz tone, 8 cells across:"+w+" Pa");
        }
    }

    // 11. a sphere that moves to and fro: the dipole p = rho a R^3/(2 r^2) cos(theta) close to it, and its particle velocity
    {
        const double f = 20.0, w = 2.0*pi*f, A = 1.0e-3;
        sound_field F(W, box(-4,4,-4,4,-4,4,0.25), {});
        int a = F.add_probe(3.0,0,0), b = F.add_probe(0,3.0,0);
        double pm = 0.0, vm = 0.0, pb = 0.0;
        const int n = 100;
        for(int q=0; q<2*n; ++q)
        {
            const double t = q/(n*f), g = std::min(1.0,t*f), r = g*g*(3.0 - 2.0*g);
            sound_field::body B = sphere(1.0,A*std::sin(w*t));
            B.v[0] = r*A*w*std::cos(w*t);
            F.set_bodies({B},3);
            F.advance(t, t + 1.0/(n*f));
            if(q>=n)
            {
                for(const smp &u : F.trace(a)) {pm = std::max(pm,std::fabs(u.p)); vm = std::max(vm,std::fabs(u.v[0]));}
                pb = std::max(pb, peak(F.trace(b)));
            }
        }
        const double pe = 1000.0*A*w*w/(2.0*9.0), ve = A*w/27.0, V = F.body_volume()/(4.0/3.0*pi);
        check(std::fabs(V - 1.0)<0.02, "the sphere on the grid: "+S(V)+" of its volume");
        check(std::fabs(pm/pe - 1.0)<0.06 && std::fabs(vm/ve - 1.0)<0.06 && pb<0.02*pm,
              "a sphere that moves to and fro at 20 Hz, 1 mm: "+S(pm,1)+" Pa at 3 radii ("+S(pe,1)+"), "+S(1000.0*vm,2)+" mm/s ("+S(1000.0*ve,2)+"), "+S(pb,1)+" Pa beside it");
    }

    // 12. a sphere that passes through the grid at 1 m/s: the water at 3 m from it moves as in potential flow, no clicks; a
    // restart on the way is the same
    {
        sound_field A(W, box(-4,4,-4,4,-4,4,0.25), {}), B(W, box(-4,4,-4,4,-4,4,0.25), {});
        int a = A.add_probe(3.0,0,0), b = B.add_probe(3.0,0,0);
        double e = 0.0, d = 0.0;
        for(int q=0; q<60; ++q)
        {
            const double t = 0.005*q, X = -0.5 + t;
            sound_field::body S1 = sphere(1.0,X);
            S1.v[0] = 1.0;
            A.set_bodies({S1},3);
            if(q>=30) B.set_bodies({S1},3);
            A.advance(t, t + 0.005);
            if(q>=30) B.advance(t, t + 0.005);
            if(q==29)
            {
                std::vector<double> v;
                A.state(v);
                B.restore(v);
            }
            if(q>=30)
            for(size_t m=0; m<A.trace(a).size(); ++m)
            {
                e = std::max(e, std::fabs(A.trace(a)[m].v[0] - 1.0/std::pow(3.0 - X,3)));
                d = std::max(d, std::fabs(A.trace(a)[m].p - B.trace(b)[m].p));
            }
        }
        check(e<0.08/27.0 && d==0.0, "a sphere that moves through the cells at 1 m/s: the water 3 m ahead within "+S(1000.0*e,2)+" mm/s of the potential flow (24-34 mm/s); a restart: largest difference "+S(d,1)+" Pa");
    }

    // 13. other shapes: a pipe (2D) in a tone, rigid and soft (the exact series of cylindrical waves), and a barge of 8 x 3 m
    // with a draught of 1.5 m in the free surface, rigid, a tone behind it (a boundary element solution, Fish Swimming
    // validation 60)
    {
        auto tri = [](sound_field::body &B, std::array<double,3> u, std::array<double,3> v, std::array<double,3> w)
        {
            for(const auto &q : {u,v,w}) B.tri.insert(B.tri.end(), q.begin(), q.end());
        };
        sound_field::body pipe, barge;
        const int n = 96;
        for(int i=0; i<n; ++i)
        {
            const double a = 2.0*pi*i/n, b = 2.0*pi*(i + 1)/n, R = 0.5;
            const std::array<double,3> A{R*std::cos(a),-1,R*std::sin(a)}, B{R*std::cos(b),-1,R*std::sin(b)}, C{B[0],1,B[2]}, D{A[0],1,A[2]};
            tri(pipe,A,C,B); tri(pipe,A,D,C);
            tri(pipe,{0,-1,0},A,B); tri(pipe,{0,1,0},C,D);
        }
        auto quad = [&](std::array<double,3> o, std::array<double,3> a, std::array<double,3> b)
        {
            auto P = [&](double u, double v) {return std::array<double,3>{o[0]+u*a[0]+v*b[0],o[1]+u*a[1]+v*b[1],o[2]+u*a[2]+v*b[2]};};
            tri(barge,P(0,0),P(1,0),P(1,1)); tri(barge,P(0,0),P(1,1),P(0,1));
        };
        quad({-4,-1.5,-1.5},{0,3,0},{8,0,0}); quad({-4,-1.5,0.5},{8,0,0},{0,3,0});
        quad({-4,-1.5,-1.5},{8,0,0},{0,0,2}); quad({-4,1.5,-1.5},{0,0,2},{8,0,0});
        quad({-4,-1.5,-1.5},{0,0,2},{0,3,0}); quad({4,-1.5,-1.5},{0,3,0},{0,0,2});

        const std::vector<std::vector<std::array<double,3> > > at = {{{1.5,0,0}, {0,0,2}, {1.5,0,1.5}, {-1.5,0,1.5}, {3,0,-1}}, {{6,0,-1}, {6,0,-3}, {0,0,-2.5}, {0,3.5,-1.5}, {7,3,-2}}};
        const std::vector<double> ex[3] = {{41.33, 63.44, 34.18, 73.92, 33.32}, {9.50, 68.78, 23.46, 55.45, 12.32}, {3.73, 9.01, 17.41, 7.72, 5.08}};
        const char *what[3] = {"a rigid pipe (2D) in a 600 Hz tone, 20 cells across", "a soft pipe (2D) in a 600 Hz tone", "a barge afloat in a 200 Hz tone, 6 cells of draught"};
        for(int c=0; c<3; ++c)
        {
            sound_field::setup G = (c<2) ? box(-5,5,-0.5,0.5,-4,4,0.05) : box(-11,10,-6,6,-8,0,0.25);
            G.twoD = (c<2);
            G.surf = (c==2);
            G.zs = 0.0;
            const double f = (c<2) ? 600.0 : 200.0;
            sound_field F(W, G, {c<2 ? tone(-3,0,0,f,100.0,1.0e9) : tone(-9,0,-3,f,100.0,1.0e9)});
            const auto &X = at[c<2 ? 0 : 1];
            std::vector<int> id;
            for(const auto &x : X) id.push_back(F.add_probe(x[0],x[1],x[2]));
            std::vector<double> cs(X.size()), sn(X.size());
            int nb = 0;
            const int m = 20, n0 = (c<2) ? 14 : 8, n1 = (c<2) ? 18 : 11;
            for(int q=0; q<n1*m; ++q)
            {
                F.set_bodies({c<2 ? pipe : barge}, c==1 ? 2 : 1);
                F.advance(q/(m*f), (q + 1)/(m*f));
                if(q>=n0*m)
                for(size_t b=0; b<X.size(); ++b)
                for(const smp &u : F.trace(id[b]))
                {
                    cs[b] += u.p*std::cos(2.0*pi*f*u.t);
                    sn[b] += u.p*std::sin(2.0*pi*f*u.t);
                    nb += (b==0);
                }
            }
            double e = 0.0, big = 0.0;
            std::string w;
            for(size_t b=0; b<X.size(); ++b)
            {
                const double p = 2.0*std::hypot(cs[b],sn[b])/nb;
                e = std::max(e, std::fabs(p - ex[c][b]));
                big = std::max(big, ex[c][b]);
                w += " " + S(p,1) + " (" + S(ex[c][b],1) + ")";
            }
            check(e<0.03*big, std::string(what[c]) + ":" + w + " Pa");
        }
    }

    if(rk==0) std::cout<<npass<<" passed, "<<nfail<<" failed"<<std::endl;
    MPI_Finalize();
    return nfail>0;
}
