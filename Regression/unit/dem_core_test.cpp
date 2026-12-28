// Standalone verification of the DEM contact core (dem_core, dem_shape): no MPI, no REEF3D.
// Build:  g++ -O2 -std=c++20 -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY -I../../src
//         dem_core_test.cpp ../../src/dem_core.cpp ../../src/dem_core_detect.cpp ../../src/dem_shape.cpp -o dem_core_test
// Run:    ./dem_core_test          (about 15 s)
//
// Tests (dry, no fluid loads): rebound height of a sphere (restitution), box sliding on an incline
// (Coulomb friction), sliding sphere going over to rolling, toppling threshold of a tall box,
// sphere-sphere and box-box collisions (linear and angular momentum), chain of touching spheres,
// stack of 5 cubes at rest, tunnelling of fast small particles through a thin plate, initial overlap,
// shape templates (volume, inertia, signed distance, quadrature), particles at rest on curved shapes,
// torque-free rotation about the intermediate axis (energy and angular momentum), buoyancy quadrature
// with wet fractions (submerged volume, righting moment, floating box at rest), rolling of a cylinder and of
// an ellipsoid on the floor and of a cylinder on a box, crossed cylinders, edge-edge contact of boxes,
// cubes down to 0.05 mm (allowed penetration), STL files that are not closed, a box landing on an edge,
// heaps with high restitution, hull of a floating body (signed distance, contacts, momentum, moving wall).
//
// Known failures are marked XFAIL with the work package of the DEM work plan that fixes them
// (Dropbox Claude/dem_review/261129_REEF3D_DEM_workplan_handoff.md). They do not fail the test; a
// known failure that passes (XPASS) does, so that the mark is removed with the fix:
//   WP 8  broad phase with one large particle among small ones
#include"dem_core.h"
#include<iostream>
#include<iomanip>
#include<sstream>
#include<cmath>
#include<string>
#include<chrono>
#include<random>
#include<algorithm>
#include<fstream>
#include<cstdio>
#include<vector>

static int nfail = 0, nxfail = 0;

static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}

// known failure until the work package wp
static void xfail(bool ok, const std::string &what, int wp)
{
    if(ok)
    {
        std::cout<<"  XPASS "<<what<<"  (marked as known failure until WP "<<wp<<": remove the mark)"<<std::endl;
        ++nfail;
        return;
    }
    std::cout<<"  XFAIL "<<what<<"  (known, WP "<<wp<<")"<<std::endl;
    ++nxfail;
}

template<class T> static std::string str(T v, int prec=5)
{
    std::ostringstream s;
    s<<std::setprecision(prec)<<v;
    return s.str();
}

static const double PI = 3.14159265358979323846;

// ---------------------------------------------------------------------------------------------
// set-up helpers: node spacing 0.15 d_eq and quadrature 6 are the defaults of dem.txt
// ---------------------------------------------------------------------------------------------

static int add_shape(dem_core &c, dem_shape S, double spacing=0.15)
{
    S.make_nodes(spacing*S.deq);
    S.make_quadrature(6);
    c.shapes.push_back(S);
    return int(c.shapes.size())-1;
}

static int sphere(dem_core &c, double r) {dem_shape S; S.build_sphere(r); return add_shape(c,S);}
static int box(dem_core &c, double lx, double ly, double lz) {dem_shape S; S.build_box(lx,ly,lz); return add_shape(c,S);}
static int cylinder(dem_core &c, double r, double l) {dem_shape S; S.build_cylinder(r,l); return add_shape(c,S);}
static int ellipsoid(dem_core &c, double a, double b, double d) {dem_shape S; S.build_ellipsoid(a,b,d,32); return add_shape(c,S);}

// one material for the particles and the walls
static void material(dem_core &c, double rho, double mu, double e)
{
    dem_material m;
    m.rho=rho; m.friction=mu; m.restitution=e;
    c.mats.push_back(m);
    c.wallmat=m;
}

static void floor_plane(dem_core &c)
{
    dem_plane p;
    p.n=dem_vec::UnitZ(); p.d=0.0;
    c.planes.push_back(p);
}

// gravity tilted by the angle th: the floor z=0 becomes an incline falling towards +x
static void incline(dem_core &c, double th) {c.gravity = 9.81*dem_vec(sin(th),0.0,-cos(th));}

static dem_body& add(dem_core &c, int shape, const dem_vec &x, const dem_vec &v=dem_vec::Zero())
{
    dem_body B;
    B.shape=shape; B.mat=0; B.x=x; B.v=v; B.id=int(c.bodies.size());
    c.bodies.push_back(B);
    return c.bodies.back();
}

static void run(dem_core &c, double dt, int nsteps) {for(int n=0; n<nsteps; ++n) c.step(dt,nullptr);}

static dem_vec momentum(const dem_core &c)
{
    dem_vec P = dem_vec::Zero();
    for(auto &B : c.bodies) P += B.m*B.v;
    return P;
}

static dem_vec angular_momentum(const dem_core &c)
{
    dem_vec L = dem_vec::Zero();
    for(auto &B : c.bodies)
    {
        dem_mat Iw = B.R*B.Ib.asDiagonal()*B.R.transpose();
        L += Iw*B.w + B.m*B.x.cross(B.v);
    }
    return L;
}

// ---------------------------------------------------------------------------------------------

static void test_bounce()
{
    std::cout<<"rebound of a sphere (r = 0.05 m) dropped from 1 m"<<std::endl;
    // the rebound height is e^2 h; the velocity of the step before the impact is not the impact
    // velocity (the speculative contact limits it), so the height is the measure
    for(double e : {0.5,1.0})
    for(double dt : {1.0e-4,1.0e-3,5.0e-3})
    {
        dem_core c;
        material(c,2650.0,0.5,e);
        floor_plane(c);
        add(c,sphere(c,0.05),dem_vec(0.0,0.0,1.05));
        c.initialize();
        double zmax=0.0;
        bool hit=false;
        for(int n=0; n<int(1.2/dt); ++n)
        {
            c.step(dt,nullptr);
            if(c.bodies[0].v(2)>0.0) hit=true;
            if(hit) zmax = std::max(zmax,c.bodies[0].x(2)-0.05);
        }
        double ratio = zmax/(e*e);
        check(std::fabs(ratio-1.0) < (dt>2.0e-3 ? 0.02 : 0.005), "e = "+str(e)+", dt = "+str(dt)+": rebound height / (e^2 h) = "+str(ratio));
    }

    dem_core c;
    material(c,2650.0,0.0,1.0);
    floor_plane(c);
    add(c,sphere(c,0.05),dem_vec(0.0,0.0,0.55));
    c.initialize();
    run(c,1.0e-3,20000);
    double zmax=0.0;
    for(int n=0; n<1000; ++n) {c.step(1.0e-3,nullptr); zmax = std::max(zmax,c.bodies[0].x(2)-0.05);}
    check(std::fabs(zmax-0.5)<0.01, "e = 1, 20 s of bouncing from 0.5 m at dt = 1 ms: apex "+str(zmax)+" m");
}

static void test_incline()
{
    std::cout<<"box 0.2 x 0.2 x 0.1 m on a 30 deg incline"<<std::endl;
    const double th = 30.0*PI/180.0;
    for(double mu : {0.3,0.5,0.7})
    {
        dem_core c;
        material(c,2650.0,mu,0.0);
        floor_plane(c);
        incline(c,th);
        add(c,box(c,0.2,0.2,0.1),dem_vec(0.0,0.0,0.05));
        c.initialize();
        run(c,2.0e-3,500);
        double a = c.bodies[0].v(0)/1.0;
        double exact = std::max(0.0,9.81*(sin(th)-mu*cos(th)));
        check(std::fabs(a-exact)<1.0e-4 && c.bodies[0].w.norm()<1.0e-4, "mu = "+str(mu)+": a = "+str(a)+" m/s2 (g (sin - mu cos) = "+str(exact)+"), no tilting");
    }

    std::cout<<"sphere launched sliding at 2 m/s, mu = 0.3"<<std::endl;
    {
        dem_core c;
        material(c,2650.0,0.3,0.0);
        floor_plane(c);
        add(c,sphere(c,0.05),dem_vec(0.0,0.0,0.05),dem_vec(2.0,0.0,0.0));
        c.initialize();
        run(c,1.0e-3,2000);
        double v=c.bodies[0].v(0), wr=c.bodies[0].w(1)*0.05;
        check(std::fabs(v-10.0/7.0)<1.0e-3 && std::fabs(wr-v)<1.0e-3, "rolls at 5/7 v0: v = "+str(v)+" m/s, w r = "+str(wr)+" m/s");
        run(c,1.0e-3,20000);
        check(std::fabs(c.bodies[0].v(0)-10.0/7.0)<1.0e-3, "20 s later: v = "+str(c.bodies[0].v(0))+" m/s (no rolling resistance)");
    }

    std::cout<<"box 0.1 x 0.1 x 0.3 m on an incline, mu = 1: topples above atan(1/3) = 18.43 deg"<<std::endl;
    for(double deg : {16.0,18.0,19.0,21.0})
    {
        dem_core c;
        material(c,2650.0,1.0,0.0);
        floor_plane(c);
        incline(c,deg*PI/180.0);
        add(c,box(c,0.1,0.1,0.3),dem_vec(0.0,0.0,0.15));
        c.initialize();
        run(c,1.0e-3,3000);
        double az = (c.bodies[0].R*dem_vec::UnitZ())(2);
        check(deg<18.43 ? az>0.999 : az<0.5, str(deg)+" deg: "+(az>0.999 ? "stands" : az<0.5 ? "topples" : "tilted, axis z = "+str(az)));
    }
}

static void test_free_rotation()
{
    std::cout<<"torque-free box 0.1 x 0.2 x 0.3 m, 10 rad/s about the intermediate axis, 10 s"<<std::endl;
    for(double dt : {1.0e-4,1.0e-3,1.0e-2})
    {
        dem_core c;
        material(c,1000.0,0.5,0.0);
        c.gravity.setZero();
        dem_body &B = add(c,box(c,0.1,0.2,0.3),dem_vec::Zero());
        B.w = dem_vec(0.05,10.0,0.05);
        c.initialize();
        double E0 = c.kinetic_energy();
        dem_vec L0 = angular_momentum(c);
        run(c,dt,int(std::lround(10.0/dt)));
        dem_vec L1 = angular_momentum(c);
        double dE = c.kinetic_energy()/E0-1.0;
        double dL = L1.norm()/L0.norm()-1.0;
        double ang = acos(std::min(1.0,L1.dot(L0)/(L1.norm()*L0.norm())))*180.0/PI;
        // implicit midpoint: energy and |L| to rounding for any time step; the direction of L in space
        // is first order in dt (the body is turned with the rate at the end of the step): 0.66 deg
        // in 10 s at dt = 10 ms
        check(std::fabs(dE)<1.0e-8 && std::fabs(dL)<1.0e-8 && ang<100.0*dt,
              "dt = "+str(dt)+": E/E0 - 1 = "+str(dE,3)+", |L|/|L0| - 1 = "+str(dL,3)+", direction of L turned by "+str(ang,3)+" deg");
    }
}

static void test_collisions()
{
    std::cout<<"oblique sphere-sphere collision, no gravity"<<std::endl;
    for(int k=0; k<2; ++k)
    {
        dem_core c;
        material(c,2650.0,k ? 0.3 : 0.0,k ? 0.5 : 1.0);
        c.gravity.setZero();
        int s1=sphere(c,0.05), s2=sphere(c,0.08);
        add(c,s1,dem_vec(-0.3,0.03,0.0),dem_vec(2.0,0.0,0.0));
        add(c,s2,dem_vec(0.3,-0.02,0.01),dem_vec(-1.0,0.0,0.0));
        c.initialize();
        double E0=c.kinetic_energy();
        dem_vec P0=momentum(c), L0=angular_momentum(c);
        run(c,1.0e-3,400);
        double dP=(momentum(c)-P0).norm()/P0.norm(), dL=(angular_momentum(c)-L0).norm()/L0.norm(), Er=c.kinetic_energy()/E0;
        bool energy = k ? Er<1.0 : std::fabs(Er-1.0)<1.0e-9;
        check(dP<1.0e-12 && dL<1.0e-11 && energy, std::string(k ? "e = 0.5, mu = 0.3" : "e = 1, mu = 0")+": dP = "+str(dP,2)+", dL = "+str(dL,2)+", E/E0 = "+str(Er,10));
    }

    std::cout<<"box-box collision (corner on face), no gravity, e = 0.5, mu = 0.3"<<std::endl;
    {
        dem_core c;
        material(c,2650.0,0.3,0.5);
        c.gravity.setZero();
        int s=box(c,0.1,0.1,0.1);
        dem_body &A = add(c,s,dem_vec(-0.2,0.03,0.0),dem_vec(1.0,0.0,0.0));
        A.q = dem_quat(Eigen::AngleAxisd(0.6,dem_vec(1.0,1.0,0.0).normalized()));
        add(c,s,dem_vec(0.2,0.0,0.02),dem_vec(-1.0,0.0,0.0));
        c.initialize();
        double E0=c.kinetic_energy(), maxpen=0.0;
        dem_vec P0=momentum(c), L0=angular_momentum(c);
        double mv=c.bodies[0].m*1.0;
        for(int n=0; n<600; ++n) {c.step(1.0e-3,nullptr); maxpen=std::max(maxpen,c.maxpen);}
        double dP=(momentum(c)-P0).norm()/mv, dL=(angular_momentum(c)-L0).norm()/L0.norm(), Er=c.kinetic_energy()/E0;
        check(dP<1.0e-12 && dL<1.0e-11 && Er<1.0 && Er>0.05 && maxpen<1.0e-4, "dP / (m v) = "+str(dP,2)+", dL = "+str(dL,2)+", E/E0 = "+str(Er)+", penetration "+str(maxpen*1000.0,2)+" mm");
    }

    std::cout<<"3 touching spheres hit by a fourth at 1 m/s, e = 1"<<std::endl;
    {
        // the simultaneous impact law gives -0.5 / 0.5 / 0.5 / 0.5, not the sequential result of a
        // Newton cradle; momentum and energy are those of the elastic impact
        dem_core c;
        material(c,2650.0,0.0,1.0);
        c.gravity.setZero();
        int s=sphere(c,0.05);
        add(c,s,dem_vec(-0.5,0.0,0.0),dem_vec(1.0,0.0,0.0));
        for(int k=0; k<3; ++k) add(c,s,dem_vec(0.1*k,0.0,0.0));
        c.initialize();
        double E0=c.kinetic_energy();
        dem_vec P0=momentum(c);
        run(c,1.0e-3,1000);
        double dP=(momentum(c)-P0).norm()/P0.norm(), Er=c.kinetic_energy()/E0;
        check(dP<1.0e-12 && std::fabs(Er-1.0)<1.0e-4, "dP = "+str(dP,2)+", E/E0 = "+str(Er,8));
    }
}

static void test_stack()
{
    std::cout<<"stack of 5 cubes of 0.1 m on the floor, mu = 0.5, dt = 10 ms, 5 s"<<std::endl;
    dem_core c;
    material(c,2650.0,0.5,0.0);
    floor_plane(c);
    int s=box(c,0.1,0.1,0.1);
    for(int n=0; n<5; ++n) add(c,s,dem_vec(0.0,0.0,0.05+0.1*n));
    c.initialize();
    double kemax=0.0, maxpen=0.0;
    for(int n=0; n<500; ++n)
    {
        c.step(1.0e-2,nullptr);
        maxpen = std::max(maxpen,c.maxpen);
        if(n>100) kemax = std::max(kemax,c.kinetic_energy());
    }
    const dem_body &T = c.bodies[4];
    double drift = T.x.head<2>().norm();

    // the faces in contact: the clipped face polygon, 4 points with the face normal (node contacts on the
    // coinciding edges had normals anywhere between the two faces)
    int nbb=0;
    double nzmin=1.0;
    for(auto &C : c.contacts)
    if(C.b>=0)
    {
        ++nbb;
        nzmin = std::min(nzmin,std::fabs(C.n(2)));
    }
    check(nbb==16 && nzmin>1.0-1.0e-6, "contacts between the cubes: "+str(nbb)+" (4 per face pair), all normals vertical (smallest |n_z| "+str(nzmin,12)+")");
    check(std::fabs(T.x(2)-0.45)<1.0e-4 && drift<1.0e-4 && kemax<1.0e-10 && maxpen<1.0e-4,
          "top cube z = "+str(T.x(2),6)+" m (0.45), drift "+str(drift*1000.0,2)+" mm, max E_kin "+str(kemax,2)+" J, penetration "+str(maxpen*1000.0,2)+" mm");
}

static void test_tunnelling()
{
    std::cout<<"tunnelling: particles at 20 m/s against a fixed plate of 2 mm, dt = 5 ms (0.1 m per step), e = 0.5"<<std::endl;
    for(int k=0; k<2; ++k)
    {
        dem_core c;
        material(c,2650.0,0.3,0.5);
        c.gravity.setZero();
        int s = k ? box(c,0.01,0.01,0.01) : sphere(c,0.005);
        int plate = box(c,0.002,0.5,0.5);
        dem_body &A = add(c,s,dem_vec(-0.33,0.0,0.0),dem_vec(20.0,0.0,0.0));
        if(k) A.w = dem_vec(30.0,20.0,10.0);
        dem_body &P = add(c,plate,dem_vec::Zero());
        P.fixed=true;
        c.initialize();
        run(c,5.0e-3,20);
        const dem_body &B = c.bodies[0];
        check(B.x(0)<0.0 && std::fabs(B.v(0)+10.0)<0.1, std::string(k ? "spinning cube of 10 mm" : "sphere of 5 mm")+": x = "+str(B.x(0))+" m, v = "+str(B.v(0))+" m/s (reflected at -10)");
    }
}

static void test_overlap()
{
    std::cout<<"two spheres (r = 0.05 m) starting with 20 mm overlap, at rest, no gravity"<<std::endl;
    dem_core c;
    material(c,2650.0,0.5,0.5);
    c.gravity.setZero();
    int s=sphere(c,0.05);
    add(c,s,dem_vec(-0.04,0.0,0.0));
    add(c,s,dem_vec(0.04,0.0,0.0));
    c.initialize();
    double vmax=0.0;
    for(int n=0; n<2000; ++n) {c.step(1.0e-3,nullptr); vmax=std::max(vmax,c.bodies[0].v.norm());}
    double gap = (c.bodies[1].x-c.bodies[0].x).norm()-0.1;
    check(std::fabs(gap)<=2.0*c.slop && vmax<1.0e-9, "pushed apart without velocity: gap after 2 s "+str(gap*1000.0,3)+" mm, max velocity "+str(vmax,2)+" m/s");
}

static void test_shapes()
{
    std::cout<<"shape templates"<<std::endl;
    dem_core c;
    {
        const double a=0.03, b=0.02, d=0.01;
        const dem_shape &S = c.shapes[ellipsoid(c,a,b,d)];
        double V = 4.0/3.0*PI*a*b*d;
        double Ix = V*(b*b+d*d)/5.0, Iz = V*(a*a+b*b)/5.0;
        check(std::fabs(S.volume/V-1.0)<1.0e-12 && std::fabs(S.inertia_unit(0)/Ix-1.0)<1.0e-12 && std::fabs(S.inertia_unit(2)/Iz-1.0)<1.0e-12,
              "ellipsoid: V/V_exact = "+str(S.volume/V)+", I/I_exact = "+str(S.inertia_unit(0)/Ix)+", "+str(S.inertia_unit(2)/Iz));
        double s1=S.sdf(dem_vec(a,0.0,0.0)), s2=S.sdf(dem_vec(0.0,0.0,d)), s0=S.sdf(dem_vec::Zero());
        dem_vec g = S.sdf_grad(dem_vec(0.0,0.0,1.2*d));
        check(std::fabs(s1)<5.0e-4 && std::fabs(s2)<5.0e-4 && std::fabs(s0+d)<1.0e-3 && g(2)>0.999,
              "ellipsoid: signed distance on the surface "+str(s1,2)+", "+str(s2,2)+" m, at the centre "+str(s0)+" m (-"+str(d)+"), gradient at the pole along z");
    }
    {
        const dem_shape &S = c.shapes[box(c,0.1,0.2,0.3)];
        double qv=0.0;
        dem_vec qc=dem_vec::Zero();
        for(size_t q=0; q<S.qp.size(); ++q) {qv+=S.qw[q]; qc+=S.qw[q]*S.qp[q];}
        check(std::fabs(S.volume/0.006-1.0)<1.0e-12 && std::fabs(qv/S.volume-1.0)<1.0e-12 && qc.norm()/qv<1.0e-12,
              "box: volume, sum of the "+str(S.qp.size())+" quadrature weights = volume, centred");
        check(std::fabs(S.sdf(dem_vec(0.05,0.0,0.0)))<1.0e-12 && std::fabs(S.sdf(dem_vec(0.0,0.0,0.0))+0.05)<1.0e-12 && std::fabs(S.sdf(dem_vec(0.08,0.14,0.15))-0.05)<1.0e-12,
              "box: signed distance on a face, at the centre and off an edge");
    }
    {
        const dem_shape &S = c.shapes[sphere(c,0.05)];
        double qv=0.0;
        for(double w : S.qw) qv+=w;
        check(std::fabs(S.volume/(4.0/3.0*PI*1.25e-4)-1.0)<1.0e-12 && std::fabs(qv/S.volume-1.0)<1.0e-12 && std::fabs(S.deq-0.1)<1.0e-12,
              "sphere: volume, quadrature weights, d_eq");
    }
    {
        const dem_shape &S = c.shapes[cylinder(c,0.05,0.2)];
        double V = PI*0.05*0.05*0.2;
        double Iz = 0.5*V*0.05*0.05, Ix = V*(3.0*0.05*0.05+0.2*0.2)/12.0;
        check(std::fabs(S.volume/V-1.0)<1.0e-12 && std::fabs(S.inertia_unit(2)/Iz-1.0)<1.0e-12 && std::fabs(S.inertia_unit(0)/Ix-1.0)<1.0e-12,
              "cylinder: volume and inertia");
    }
}

static void test_wet_fraction()
{
    std::cout<<"buoyancy quadrature with wet fractions (box 0.2 x 0.2 x 0.1 m, quadrature 6, water level 0)"<<std::endl;
    dem_core c;
    material(c,900.0,0.5,0.0);
    int s=box(c,0.2,0.2,0.1);
    const dem_shape &S = c.shapes[s];

    // submerged volume and its moment about the centre for the centre at zc and the orientation R
    auto submerged = [&](const dem_mat &R, double zc, dem_vec &M)
    {
        double v=0.0, hz;
        M.setZero();
        for(size_t q=0; q<S.qp.size(); ++q)
        {
            dem_vec r = R*S.qp[q];
            double w = S.wet_fraction(R,zc+r(2),0.0,hz)*S.qw[q];
            v += w;
            M += r.cross(w*dem_vec::UnitZ());
        }
        return v;
    };

    {
        // upright: exact for any draft
        double err=0.0;
        dem_vec M;
        for(double zc : {0.06,0.05,0.031,0.0123,0.0,-0.0077,-0.04,-0.05,-0.07})
        {
            double draft = std::max(0.0,std::min(0.1,0.05-zc));
            err = std::max(err,std::fabs(submerged(dem_mat::Identity(),zc,M)-0.04*draft));
        }
        check(err<1.0e-15, "upright: submerged volume = waterplane area x draft for 9 drafts (error "+str(err,2)+" m3)");
    }
    {
        // heel about y near the draft of rho = 900, against the submerged prism from a fine sampling of
        // the cross-section; the point in/out test gives no or the wrong righting moment below 5 deg
        double emax=0.0, vmax=0.0;
        for(double deg : {1.0,2.0,5.0,10.0})
        {
            double th = deg*PI/180.0;
            dem_mat R = Eigen::AngleAxisd(th,dem_vec::UnitY()).toRotationMatrix();
            dem_vec M;
            double zc = -0.04/cos(th);
            double v = submerged(R,zc,M);

            const int N=800;
            double Vex=0.0, Mex=0.0, dV=0.2*0.1/double(N*N)*0.2;
            for(int i=0; i<N; ++i)
            for(int k=0; k<N; ++k)
            {
                dem_vec r = R*dem_vec(-0.1+(i+0.5)*0.2/N,0.0,-0.05+(k+0.5)*0.1/N);
                if(zc+r(2)<0.0) {Vex += dV; Mex -= r(0)*dV;}
            }
            vmax = std::max(vmax,std::fabs(v/Vex-1.0));
            emax = std::max(emax,std::fabs(M(1)/Mex-1.0));
        }
        check(vmax<0.01 && emax<0.1, "heel of 1, 2, 5, 10 deg: submerged volume within "+str(vmax,2)+" (0.01), righting moment within "+str(emax,2)+" (0.1) of the exact prism");
    }
    {
        // free heave with the buoyancy of the adapter (fluid_nhflow) and a linear damping: the box comes
        // to rest at the draft of 0.09 m
        dem_core f;
        material(f,900.0,0.5,0.0);
        add(f,box(f,0.2,0.2,0.1),dem_vec(0.0,0.0,0.0));
        f.initialize();
        const dem_shape &Sf = f.shapes[0];
        dem_body &B = f.bodies[0];
        double zmin=1.0e9, zmax=-1.0e9;
        for(int n=0; n<4000; ++n)
        {
            double hz;
            B.F.setZero();
            B.T.setZero();
            for(size_t q=0; q<Sf.qp.size(); ++q)
            {
                dem_vec r = B.R*Sf.qp[q];
                dem_vec Fq = -Sf.wet_fraction(B.R,B.x(2)+r(2),0.0,hz)*Sf.qw[q]*1000.0*f.gravity;
                B.F += Fq;
                B.T += r.cross(Fq);
            }
            B.K = 40.0;
            B.Kr = 0.05;
            f.step(5.0e-3,nullptr);
            if(n>=3000) {zmin=std::min(zmin,B.x(2)); zmax=std::max(zmax,B.x(2));}
        }
        check(std::fabs(0.5*(zmin+zmax)+0.04)<1.0e-5 && zmax-zmin<1.0e-5, "floating box, rho = 900: centre at "+str(0.5*(zmin+zmax),6)+" m (-0.04), at rest within "+str((zmax-zmin)*1000.0,2)+" mm");
    }
}

static void test_curved_rest()
{
    std::cout<<"particles at rest on curved shapes"<<std::endl;
    {
        dem_core c;
        material(c,2650.0,0.5,0.0);
        floor_plane(c);
        add(c,ellipsoid(c,0.03,0.02,0.01),dem_vec(0.0,0.0,0.02));
        c.initialize();
        run(c,1.0e-3,2000);
        check(std::fabs(c.bodies[0].x(2)-0.01)<1.0e-4 && c.kinetic_energy()<1.0e-12, "ellipsoid (0.03, 0.02, 0.01) on the floor on its flat side: z = "+str(c.bodies[0].x(2),6)+" m (0.01)");
    }
    {
        dem_core c;
        material(c,2650.0,0.5,0.0);
        int e=ellipsoid(c,0.03,0.02,0.01), s=sphere(c,0.02);
        dem_body &E = add(c,e,dem_vec::Zero());
        E.fixed=true;
        add(c,s,dem_vec(0.0,0.0,0.035));
        c.initialize();
        run(c,1.0e-3,1000);
        const dem_body &B = c.bodies[1];
        check(std::fabs(B.x(2)-0.03)<1.0e-4 && B.x.head<2>().norm()<1.0e-6, "sphere (r = 0.02) on top of the fixed ellipsoid: z = "+str(B.x(2),6)+" m (0.03)");
    }
}

static void test_curved_rolling()
{
    const double th = 10.0*PI/180.0;
    std::cout<<"rolling without slipping down a 10 deg incline, mu = 0.6, node spacing 0.15 d_eq"<<std::endl;
    {
        // cylinder with its axis along y: a = 2/3 g sin
        dem_core c;
        material(c,2650.0,0.6,0.0);
        floor_plane(c);
        incline(c,th);
        dem_body &B = add(c,cylinder(c,0.05,0.2),dem_vec(0.0,0.0,0.05));
        B.q = dem_quat(Eigen::AngleAxisd(PI/2.0,dem_vec::UnitX()));
        c.initialize();
        run(c,1.0e-3,1000);
        double a = c.bodies[0].v(0)/1.0, exact = 2.0/3.0*9.81*sin(th);
        check(std::fabs(a/exact-1.0)<0.03 && std::fabs(c.bodies[0].x(2)-0.05)<1.0e-4, "cylinder r = 0.05, L = 0.2 on the floor: a = "+str(a)+" m/s2 (2/3 g sin = "+str(exact)+", 3 %)");
    }
    {
        // wheel-like ellipsoid of revolution about y: I = 2/5 m r^2, a = 5/7 g sin
        dem_core c;
        material(c,2650.0,0.6,0.0);
        floor_plane(c);
        incline(c,th);
        add(c,ellipsoid(c,0.05,0.02,0.05),dem_vec(0.0,0.0,0.05));
        c.initialize();
        run(c,1.0e-3,1000);
        double a = c.bodies[0].v(0)/1.0, exact = 5.0/7.0*9.81*sin(th), y = c.bodies[0].x(1);
        check(std::fabs(a/exact-1.0)<0.05 && std::fabs(y)<2.0e-3, "ellipsoid (0.05, 0.02, 0.05) on the floor: a = "+str(a)+" m/s2 (5/7 g sin = "+str(exact)+", 5 %), sideways drift "+str(y*1000.0,3)+" mm (2 mm)");
    }
    {
        // the same cylinder on the top face of a fixed box (body - body contact)
        dem_core c;
        material(c,2650.0,0.6,0.0);
        incline(c,th);
        int sb=box(c,4.0,0.4,0.1), sc=cylinder(c,0.05,0.2);
        dem_body &P = add(c,sb,dem_vec(1.5,0.0,-0.05));
        P.fixed=true;
        dem_body &B = add(c,sc,dem_vec(0.0,0.0,0.05));
        B.q = dem_quat(Eigen::AngleAxisd(PI/2.0,dem_vec::UnitX()));
        c.initialize();
        run(c,1.0e-3,1000);
        double a = c.bodies[1].v(0)/1.0, exact = 2.0/3.0*9.81*sin(th);
        check(std::fabs(a/exact-1.0)<0.03 && std::fabs(c.bodies[1].x(2)-0.05)<1.0e-4, "cylinder on a fixed box: a = "+str(a)+" m/s2 (3 %), z = "+str(c.bodies[1].x(2),6)+" m (0.05)");
    }
    {
        // crossed cylinders, no gravity: the upper one comes down at 0.2 m/s, e = 0. The contact is off
        // its centre, so it tips; the distance of the two axes must not fall below r1 + r2
        dem_core c;
        material(c,2650.0,0.5,0.0);
        c.gravity.setZero();
        int sc=cylinder(c,0.05,0.3);
        dem_body &A = add(c,sc,dem_vec(0.013,0.0,0.0));
        A.fixed=true;
        A.q = dem_quat(Eigen::AngleAxisd(PI/2.0,dem_vec::UnitY()));
        dem_body &B = add(c,sc,dem_vec(0.0,0.009,0.105),dem_vec(0.0,0.0,-0.2));
        B.q = dem_quat(Eigen::AngleAxisd(PI/2.0,dem_vec::UnitX()));
        c.initialize();
        double dmin=1.0e9;
        for(int n=0; n<300; ++n)
        {
            c.step(1.0e-3,nullptr);
            dem_vec dA = c.bodies[0].R.col(2), dB = c.bodies[1].R.col(2);
            dem_vec nx = dA.cross(dB);
            dmin = std::min(dmin,std::fabs((c.bodies[1].x-c.bodies[0].x).dot(nx))/nx.norm());
        }
        double pen = 0.1-dmin;
        check(pen<2.0e-4 && pen>-1.0e-3, "crossed cylinders: the surfaces interpenetrate "+str(pen*1000.0,3)+" mm (0.2 mm)");
    }
}

static void test_edge_edge()
{
    std::cout<<"edge-edge: box 0.31 x 0.05 x 0.05 m (edge down) at 0.5 m/s onto a fixed crossed box (edge up), no gravity, e = 0"<<std::endl;
    dem_core c;
    material(c,2650.0,0.5,0.0);
    c.gravity.setZero();
    int s=box(c,0.31,0.05,0.05);
    const double zc = 0.05*sqrt(2.0);      // centre height at edge contact
    dem_body &A = add(c,s,dem_vec(0.0137,0.0,0.0));
    A.fixed=true;
    A.q = dem_quat(Eigen::AngleAxisd(PI/4.0,dem_vec::UnitX()));
    dem_body &B = add(c,s,dem_vec(0.0,0.0,zc+0.05),dem_vec(0.0,0.0,-0.5));
    B.q = dem_quat(Eigen::AngleAxisd(PI/2.0,dem_vec::UnitZ())*Eigen::AngleAxisd(PI/4.0,dem_vec::UnitX()));
    c.initialize();
    double zmin=1.0e9;
    for(int n=0; n<400; ++n) {c.step(1.0e-3,nullptr); zmin=std::min(zmin,c.bodies[1].x(2));}
    double pen = zc-zmin;
    check(pen<0.5e-3 && pen>-0.5e-3, "the edges interpenetrate "+str(pen*1000.0,3)+" mm (0.5 mm)");
}

static void test_rolling_friction()
{
    std::cout<<"rolling and twisting friction: sphere of r = 0.05 m on a plane, mu = 0.5"<<std::endl;
    const double r=0.05;
    // rolling at 1 m/s: deceleration (5/7) mu_r g
    for(double mur : {0.02,0.1})
    {
        dem_core c;
        material(c,2650.0,0.5,0.0);
        c.mats[0].rolling=mur; c.wallmat.rolling=mur;
        floor_plane(c);
        dem_body &B = add(c,sphere(c,r),dem_vec(0.0,0.0,r),dem_vec(1.0,0.0,0.0));
        B.w = dem_vec(0.0,1.0/r,0.0);
        c.initialize();
        const double dt=1.0e-3;
        const int n = int(0.5*1.0/((5.0/7.0)*mur*9.81)/dt);     // half the time to rest
        run(c,dt,n);
        double a = (1.0-c.bodies[0].v(0))/(n*dt);
        double exact = (5.0/7.0)*mur*9.81;
        check(std::fabs(a/exact-1.0)<0.03, "mu_r = "+str(mur)+": deceleration "+str(a)+" m/s2, (5/7) mu_r g = "+str(exact)+" m/s2");
        run(c,dt,2*n);
        check(std::fabs(c.bodies[0].v(0))<1.0e-6 && std::fabs(c.bodies[0].w(1))<1.0e-5, "mu_r = "+str(mur)+": comes to rest (v = "+str(c.bodies[0].v(0))+" m/s)");
    }
    // on an incline the sphere stays for tan(th) < mu_r and rolls with (5/7) g (sin th - mu_r cos th) above
    for(double thd : {4.0,8.0})
    {
        const double th = thd*PI/180.0, mur=0.1;
        dem_core c;
        material(c,2650.0,0.5,0.0);
        c.mats[0].rolling=mur; c.wallmat.rolling=mur;
        floor_plane(c);
        incline(c,th);
        add(c,sphere(c,r),dem_vec(0.0,0.0,r));
        c.initialize();
        run(c,1.0e-3,1000);
        double a = c.bodies[0].v(0)/1.0;
        double exact = std::max(0.0,(5.0/7.0)*9.81*(sin(th)-mur*cos(th)));
        check(std::fabs(a-exact) < 0.03*exact+1.0e-6, "mu_r = 0.1, incline of "+str(thd)+" deg (tan = "+str(tan(th),3)+"): acceleration "+str(a)+" m/s2, exact "+str(exact)+" m/s2");
    }
    // spinning about the vertical: d omega/dt = (5/2) mu_t g / r
    {
        const double mut=0.05;
        dem_core c;
        material(c,2650.0,0.5,0.0);
        c.mats[0].twisting=mut; c.wallmat.twisting=mut;
        floor_plane(c);
        dem_body &B = add(c,sphere(c,r),dem_vec(0.0,0.0,r));
        B.w = dem_vec(0.0,0.0,20.0);
        c.initialize();
        run(c,1.0e-3,400);
        double a = (20.0-c.bodies[0].w(2))/0.4;
        double exact = 2.5*mut*9.81/r;
        check(std::fabs(a/exact-1.0)<0.03, "mu_t = 0.05: spin about the vertical slows at "+str(a)+" rad/s2, (5/2) mu_t g / r = "+str(exact)+" rad/s2");
        // without twisting friction the spin stays
        dem_core c0;
        material(c0,2650.0,0.5,0.0);
        c0.mats[0].rolling=0.1; c0.wallmat.rolling=0.1;
        floor_plane(c0);
        dem_body &B0 = add(c0,sphere(c0,r),dem_vec(0.0,0.0,r));
        B0.w = dem_vec(0.0,0.0,20.0);
        c0.initialize();
        run(c0,1.0e-3,400);
        check(std::fabs(c0.bodies[0].w(2)-20.0)<1.0e-9, "mu_t = 0, mu_r = 0.1: the spin about the vertical stays ("+str(c0.bodies[0].w(2))+" rad/s)");
    }
    // two spinning spheres pressed together, no gravity: momentum and angular momentum are kept, the relative spin goes
    {
        dem_core c;
        material(c,2650.0,0.5,0.0);
        c.mats[0].rolling=0.2; c.mats[0].twisting=0.2;
        c.gravity.setZero();
        int s=sphere(c,r);
        dem_body &A = add(c,s,dem_vec(0.0,0.0,0.0),dem_vec(0.05,0.0,0.0));
        A.w = dem_vec(3.0,5.0,7.0);
        dem_body &B = add(c,s,dem_vec(2.0*r,0.0,0.0),dem_vec(-0.05,0.0,0.0));
        B.w = dem_vec(-2.0,1.0,-4.0);
        c.initialize();
        dem_vec L0 = angular_momentum(c), P0 = momentum(c);
        run(c,1.0e-3,50);
        dem_vec L1 = angular_momentum(c), P1 = momentum(c);
        check((L1-L0).norm()<1.0e-10*L0.norm() && (P1-P0).norm()<1.0e-12, "two spinning spheres pressed together, mu_r = mu_t = 0.2: angular momentum kept (relative change "+str((L1-L0).norm()/L0.norm())+")");
    }
}

static void test_wet_restitution()
{
    std::cout<<"restitution in water (E 35): sphere of d = 10 mm, 2650 kg/m3, at 0.5 m/s on a wall, e_dry = 0.9, water of 1000 kg/m3, no gravity"<<std::endl;
    const double r=0.005, u0=0.5, ed=0.9, rhof=1000.0;
    double worst=0.0;
    std::string list;
    for(double St : {5.0,20.0,50.0,100.0,300.0,1000.0})
    {
        dem_core c;
        material(c,2650.0,0.0,ed);
        c.gravity.setZero();
        c.wetrest=true;
        floor_plane(c);
        dem_body &B = add(c,sphere(c,r),dem_vec(0.0,0.0,r+0.001),dem_vec(0.0,0.0,-u0));
        // viscosity for this Stokes number, St = (rho_p + C_a rho_f) d u/(9 mu)
        B.cpl.fluidcount=1; B.cpl.rhof=rhof; B.cpl.nuf=(2650.0+0.5*rhof)*2.0*r*u0/(9.0*St*rhof);
        c.initialize();
        run(c,1.0e-4,100);
        double ratio = c.bodies[0].v(2)/(ed*u0);
        double exact = exp(-35.0/St);
        worst = std::max(worst,std::fabs(ratio-exact));
        list += (list.size() ? ", " : "") + str(St)+": "+str(ratio,3);
    }
    check(worst<1.0e-3, "e/e_dry for St = "+list+"; largest difference to exp(-35/St) "+str(worst));
    {
        // dry particle (no fluid sampled): the dry value
        dem_core c;
        material(c,2650.0,0.0,ed);
        c.gravity.setZero();
        c.wetrest=true;
        floor_plane(c);
        add(c,sphere(c,r),dem_vec(0.0,0.0,r+0.001),dem_vec(0.0,0.0,-u0));
        c.initialize();
        run(c,1.0e-4,100);
        check(std::fabs(c.bodies[0].v(2)/(ed*u0)-1.0)<1.0e-9, "no fluid at the particle: e/e_dry = "+str(c.bodies[0].v(2)/(ed*u0)));
    }
    {
        // two equal spheres head-on: reduced mass m/2 and reduced radius r/2, i.e. twice the Stokes number
        // of one of them hitting a wall with the relative velocity
        const double St=50.0;
        dem_core c;
        material(c,2650.0,0.0,ed);
        c.gravity.setZero();
        c.wetrest=true;
        int s=sphere(c,r);
        for(int k=0; k<2; ++k)
        {
            dem_body &B = add(c,s,dem_vec(k ? 2.0*r+0.001 : 0.0,0.0,0.0),dem_vec(k ? -0.5*u0 : 0.5*u0,0.0,0.0));
            B.cpl.fluidcount=1; B.cpl.rhof=rhof; B.cpl.nuf=(2650.0+0.5*rhof)*2.0*r*u0/(9.0*St*rhof);
        }
        c.initialize();
        run(c,1.0e-4,100);
        double ratio = (c.bodies[1].v(0)-c.bodies[0].v(0))/(ed*u0);
        check(std::fabs(ratio-exp(-35.0/(2.0*St)))<1.0e-3, "two equal spheres head-on, St = 50 each: e/e_dry = "+str(ratio,3)+", exp(-35/100) = "+str(exp(-35.0/(2.0*St)),3));
    }
}

// ASCII STL of a box with the edges lx, ly, lz, turned by the angle about z and moved to x0
static std::vector<dem_vec> write_box_stl(const std::string &file, double lx, double ly, double lz, double angle, const dem_vec &x0)
{
    dem_mat Rz; Rz = Eigen::AngleAxisd(angle,dem_vec::UnitZ());
    std::vector<dem_vec> v;
    for(int k=0; k<8; ++k)
    v.push_back(x0 + Rz*dem_vec((k&1 ? 0.5 : -0.5)*lx,(k&2 ? 0.5 : -0.5)*ly,(k&4 ? 0.5 : -0.5)*lz));
    const int f[12][3] = {{0,2,1},{1,2,3},{4,5,6},{5,7,6},{0,1,4},{1,5,4},{2,6,3},{3,6,7},{0,4,2},{2,4,6},{1,3,5},{3,7,5}};
    std::ofstream o(file);
    o<<std::setprecision(17)<<"solid box\n";
    for(auto &t : f)
    {
        o<<"facet normal 0 0 0\nouter loop\n";
        for(int k=0; k<3; ++k) o<<"vertex "<<v[t[k]](0)<<" "<<v[t[k]](1)<<" "<<v[t[k]](2)<<"\n";
        o<<"endloop\nendfacet\n";
    }
    o<<"endsolid box\n";
    return v;
}

static void test_stl_orientation()
{
    std::cout<<"STL orientation: the shape keeps the rotation from its principal frame to the frame of the file"<<std::endl;
    const std::string file = "dem_core_test_box.stl";
    const dem_vec x0(0.3,-0.2,0.1);
    {
        // box 1 x 2 x 3 turned by 30 deg about z: frame * body vertices + centroid are the vertices of the file
        std::vector<dem_vec> v = write_box_stl(file,0.1,0.2,0.3,30.0*PI/180.0,x0);
        dem_shape S;
        bool ok = S.build_mesh(file,1.0,24);
        double dmax=0.0;
        for(auto &y : S.vert)
        {
            dem_vec x = x0 + S.frame*y;
            double d=1.0e30;
            for(auto &q : v) d = std::min(d,(x-q).norm());
            dmax = std::max(dmax,d);
        }
        // the long axis (smallest moment, body x) is the z axis of the file, the other two are turned by 30 deg
        double ang = atan2(fabs(S.frame(1,2)),fabs(S.frame(0,2)))*180.0/PI;
        check(ok && dmax<1.0e-12 && std::fabs(S.frame.determinant()-1.0)<1.0e-12, "box 1 x 2 x 3 turned by 30 deg about z: frame x body + centroid gives the vertices of the file (largest distance "+str(dmax)+" m)");
        check(std::fabs(std::fabs(S.frame(2,0))-1.0)<1.0e-9 && (std::fabs(ang-30.0)<1.0e-6 || std::fabs(ang-60.0)<1.0e-6), "principal axes: smallest moment along z of the file, the others at "+str(ang)+" deg to x");
        dem_vec I = S.inertia_unit;
        dem_vec Ie = 0.006/12.0*dem_vec(0.01+0.04,0.01+0.09,0.04+0.09);
        check((I-Ie).norm()<1.0e-9*Ie.norm(), "principal moments per unit density "+str(I(0))+", "+str(I(1))+", "+str(I(2))+" m5");
    }
    {
        // cube: three equal moments, no rotation
        write_box_stl(file,0.1,0.1,0.1,30.0*PI/180.0,x0);
        dem_shape S;
        S.build_mesh(file,1.0,24);
        check((S.frame-dem_mat::Identity()).norm()<1.0e-14, "cube turned by 30 deg: frame = I");
    }
    {
        // square bar 1 x 1 x 3 along z, turned by 30 deg about z: two equal moments, no rotation in their plane
        write_box_stl(file,0.1,0.1,0.3,30.0*PI/180.0,x0);
        dem_shape S;
        S.build_mesh(file,1.0,24);
        dem_mat E; E<<0,1,0, 0,0,1, 1,0,0;      // body x = file z, body y = file x, body z = file y
        check((S.frame-E).norm()<1.0e-9, "bar 1 x 1 x 3 turned by 30 deg about its axis: body axes along the axes of the file (z, x, y)");
    }
    std::remove(file.c_str());
}

static void test_rolling_cylinder()
{
    std::cout<<"small cylinder (r = 3 mm, l = 8 mm) rolling on a plane and on a box, launched sliding at 0.2 m/s, e = 0.3"<<std::endl;
    // from sliding to rolling with 2/3 of the velocity, and then no loss: the surface nodes beside the
    // rolling line do not take load (they did: 60 % of the velocity gone after 1 s at dt = 2 ms)
    for(double dt : {5.0e-4,2.0e-3,5.0e-3})
    {
        dem_core c;
        material(c,2650.0,0.5,0.3);
        floor_plane(c);
        dem_body &B = add(c,cylinder(c,0.003,0.008),dem_vec(0.0,0.0,0.003),dem_vec(0.2,0.0,0.0));
        B.q = dem_quat(Eigen::AngleAxisd(0.5*PI,dem_vec::UnitX()));
        c.initialize();
        run(c,dt,int(0.2/dt));
        double v1 = c.bodies[0].v(0);
        run(c,dt,int(1.0/dt));
        double v2 = c.bodies[0].v(0);
        check(std::fabs(v1/(0.2*2.0/3.0)-1.0)<0.01 && std::fabs(v2/v1-1.0)<0.002 && std::fabs(c.bodies[0].x(2)-0.003)<2.0e-5,
              "dt = "+str(dt)+": v = "+str(v1,4)+" m/s after 0.2 s (2/3 v0 = 0.1333), "+str(v2,4)+" m/s after 1.2 s");
    }
    // the same on a fixed box: between two bodies the deepest point of the curved surface is the contact
    for(double dt : {5.0e-4,2.0e-3,5.0e-3})
    {
        dem_core c;
        material(c,2650.0,0.5,0.3);
        dem_body &F = add(c,box(c,1.0,0.2,0.02),dem_vec(0.3,0.0,0.01));
        F.fixed=true;
        dem_body &B = add(c,cylinder(c,0.003,0.008),dem_vec(0.0,0.0,0.023),dem_vec(0.2,0.0,0.0));
        B.q = dem_quat(Eigen::AngleAxisd(0.5*PI,dem_vec::UnitX()));
        c.initialize();
        run(c,dt,int(0.2/dt));
        double v1 = c.bodies[1].v(0);
        run(c,dt,int(1.0/dt));
        double v2 = c.bodies[1].v(0);
        check(std::fabs(v1/(0.2*2.0/3.0)-1.0)<0.01 && std::fabs(v2/v1-1.0)<0.002 && std::fabs(c.bodies[1].x(2)-0.023)<2.0e-5,
              "on a fixed box, dt = "+str(dt)+": v = "+str(v1,4)+" m/s after 0.2 s, "+str(v2,4)+" m/s after 1.2 s");
    }
    {
        // two ellipsoids, one fixed, the other resting on top of it: at rest on one contact point
        dem_core c;
        material(c,2650.0,0.5,0.0);
        int s = ellipsoid(c,0.03,0.02,0.01);
        dem_body &F = add(c,s,dem_vec(0.0,0.0,0.0));
        F.fixed=true;
        add(c,s,dem_vec(0.0,0.0,0.0201));
        c.initialize();
        run(c,1.0e-3,2000);
        check(std::fabs(c.bodies[1].x(2)-0.02)<5.0e-5 && c.bodies[1].x.head<2>().norm()<1.0e-3 && c.kinetic_energy()<1.0e-9 && c.ncontacts<=1, "ellipsoid resting on a fixed ellipsoid (flat sides): z = "+str(c.bodies[1].x(2),6)+" m (0.02), "+str(1000.0*c.bodies[1].x.head<2>().norm(),3)+" mm off the axis, kinetic energy "+str(c.kinetic_energy())+" J, "+str(c.ncontacts)+" contacts");
    }
    {
        // cylinder standing on its end face, and tilted on its rim: the nodes of the end face and the rim carry it
        dem_core c;
        material(c,2650.0,0.5,0.0);
        floor_plane(c);
        add(c,cylinder(c,0.02,0.03),dem_vec(0.0,0.0,0.0151));
        c.initialize();
        run(c,1.0e-3,1000);
        check(std::fabs(c.bodies[0].x(2)-0.015)<2.0e-5 && c.kinetic_energy()<1.0e-12, "cylinder (r = 20 mm, l = 30 mm) standing on its end: z = "+str(c.bodies[0].x(2),6)+" m (0.015)");
        dem_core t;
        material(t,2650.0,0.5,0.0);
        floor_plane(t);
        dem_body &B = add(t,cylinder(t,0.02,0.03),dem_vec(0.0,0.0,0.0185));
        B.q = dem_quat(Eigen::AngleAxisd(10.0*PI/180.0,dem_vec::UnitY()));
        t.initialize();
        run(t,1.0e-3,3000);
        check(std::fabs(t.bodies[0].x(2)-0.015)<5.0e-5 && t.kinetic_energy()<1.0e-9, "the same tilted by 10 deg: falls back onto its end, z = "+str(t.bodies[0].x(2),6)+" m");
    }
}

static void test_box_drops()
{
    std::cout<<"60 random drops of a box (cube of 16 mm or box 40 x 30 x 16 mm) on a fixed tilted box, 1 to 2 m/s, dt = 2 ms"<<std::endl;
    // largest depth of a surface node of one box in the other, over each drop. The points of a contact
    // patch that close within the step keep their place in the manifold reduction (before: mean 0.10 mm)
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    double worst=0.0, sum=0.0;
    const int NT=60;
    for(int tr=0; tr<NT; ++tr)
    {
        dem_core c;
        material(c,2650.0,0.5,0.2);
        floor_plane(c);
        int s1 = box(c,0.016,0.016,0.016), s2 = box(c,0.04,0.03,0.016);
        dem_body &F = add(c,s2,dem_vec(0.0,0.0,0.008));
        F.fixed=true;
        F.q = dem_quat(Eigen::AngleAxisd(0.5*u(rng),dem_vec(u(rng),u(rng),u(rng)).normalized()));
        dem_body B0;
        dem_vec x(0.012*u(rng),0.012*u(rng),0.045), v(0.3*u(rng),0.3*u(rng),0.0);
        v(2) = -1.0-u(rng);
        dem_vec w(8.0*u(rng),8.0*u(rng),8.0*u(rng));
        double ang = 3.0*u(rng);
        dem_vec ax(u(rng),u(rng),u(rng));
        dem_body &B = add(c,tr%2 ? s2 : s1,x,v);
        B.w = w;
        B.q = dem_quat(Eigen::AngleAxisd(ang,ax.normalized()));
        c.initialize();
        double pm=0.0;
        for(int n=0; n<150; ++n)
        {
            c.step(2.0e-3,nullptr);
            for(int sd=0; sd<2; ++sd)
            {
                const dem_body &P = c.bodies[sd], &Q = c.bodies[1-sd];
                for(auto &y : c.shapes[P.shape].nodes)
                pm = std::max(pm,-c.shapes[Q.shape].sdf(Q.R.transpose()*(P.x+P.R*y-Q.x)));
            }
        }
        worst = std::max(worst,pm);
        sum += pm;
    }
    check(sum/NT<4.0e-5 && worst<5.0e-4, "largest interpenetration: mean "+str(1000.0*sum/NT,3)+" mm (0.04), worst "+str(1000.0*worst,3)+" mm (0.5)");
}

static void test_level_set_far()
{
    std::cout<<"level set away from the surface (a sphere of 3 mm has its centre 3 mm from the surface of its partner): ellipsoid 5 x 3 x 2 mm"<<std::endl;
    // the points at the distance off along the normal of the ellipsoid, for the analytic ellipsoid and for
    // the same shape as an STL file (grid level set, outside the grid from 0.9 mm on)
    dem_shape E;
    E.build_ellipsoid(0.005,0.003,0.002,32);
    const std::string file = "dem_core_test_ellipsoid.stl";
    {
        std::ofstream o(file);
        o<<std::setprecision(17)<<"solid e\n";
        for(size_t t=0; t<E.tri.size(); t+=3)
        {
            o<<"facet normal 0 0 0\nouter loop\n";
            for(int k=0; k<3; ++k) o<<"vertex "<<E.vert[E.tri[t+k]](0)<<" "<<E.vert[E.tri[t+k]](1)<<" "<<E.vert[E.tri[t+k]](2)<<"\n";
            o<<"endloop\nendfacet\n";
        }
        o<<"endsolid e\n";
    }
    dem_shape M, W;
    M.build_mesh(file,1.0,32);
    W.build_mesh(file,1.0,32,0.006);      // grid reaching 6 mm from the surface, for spheres up to that radius
    std::remove(file.c_str());

    std::mt19937 rng(1);
    std::normal_distribution<double> g(0.0,1.0);
    for(double off : {0.0005,0.003,0.006})
    {
        double ee=0.0, ea=0.0, me=0.0, ma=0.0, we=0.0, wa=0.0;
        for(int k=0; k<2000; ++k)
        {
            dem_vec d(g(rng),g(rng),g(rng));
            d.normalize();
            dem_vec p(0.005*d(0),0.003*d(1),0.002*d(2)), n(d(0)/0.005,d(1)/0.003,d(2)/0.002);
            n.normalize();
            dem_vec y = p + off*n;
            ee = std::max(ee,std::fabs(E.sdf(y)-off));
            ea = std::max(ea,std::acos(std::min(1.0,E.sdf_grad(y).dot(n))));
            dem_vec yb = M.frame.transpose()*y;
            me = std::max(me,std::fabs(M.sdf(yb)-off));
            ma = std::max(ma,std::acos(std::min(1.0,(M.frame*M.sdf_grad(yb)).dot(n))));
            dem_vec yw = W.frame.transpose()*y;
            we = std::max(we,std::fabs(W.sdf(yw)-off));
            wa = std::max(wa,std::acos(std::min(1.0,(W.frame*W.sdf_grad(yw)).dot(n))));
        }
        check(ee<1.0e-10 && ea<1.0e-6, str(1000.0*off)+" mm from the surface, ellipsoid: distance exact to "+str(ee)+" m, normal to "+str(ea)+" rad");
        check(we<5.0e-5 && wa<9.0*PI/180.0, str(1000.0*off)+" mm from the surface, STL with a grid for spheres of 6 mm: distance within "+str(1000.0*we,3)+" mm, normal within "+str(wa*180.0/PI,3)+" deg");
        check(me<(off<0.001 ? 5.0e-5 : 0.06*off) && ma<12.0*PI/180.0, str(1000.0*off)+" mm from the surface, STL with the grid of 3 cells: distance within "+str(1000.0*me,3)+" mm, normal within "+str(ma*180.0/PI,3)+" deg (before at 3 mm: 0.34 mm and 53 deg)");
    }
    {
        // a sphere of 3 mm dropped on the side of the fixed ellipsoid rolls off it without going in
        dem_core c;
        material(c,2650.0,0.5,0.0);
        dem_body &F = add(c,ellipsoid(c,0.005,0.003,0.002),dem_vec(0.0,0.0,0.0));
        F.fixed=true;
        add(c,sphere(c,0.003),dem_vec(0.002,0.001,0.0056));
        c.initialize();
        double worst=0.0;
        for(int n=0; n<400; ++n)
        {
            c.step(1.0e-3,nullptr);
            const dem_vec &x = c.bodies[1].x;
            if(x(2)>0.0)
            worst = std::max(worst,0.003-c.shapes[0].sdf(x));
        }
        check(worst<3.0e-5 && c.bodies[1].x(2)<0.0, "sphere of 3 mm dropped on the side of the fixed ellipsoid and rolling off: largest penetration "+str(1000.0*worst,3)+" mm (0.03)");
    }
}

static void test_stl_nodes()
{
    std::cout<<"STL shapes: corner, edge and face nodes (cube of 0.1 m as an STL file)"<<std::endl;
    const std::string file = "dem_core_test_cube.stl";
    write_box_stl(file,0.1,0.1,0.1,0.0,dem_vec::Zero());
    dem_core c;
    material(c,2650.0,0.5,0.0);
    floor_plane(c);
    dem_shape S;
    S.build_mesh(file,1.0,24);
    std::remove(file.c_str());
    int s = add_shape(c,S);
    int nk[3] = {0,0,0};
    for(char k : c.shapes[s].nodeside) ++nk[k==0 ? 0 : (k==3 ? 1 : 2)];
    // 12 triangles: the diagonals of the six faces are not edges of the cube
    check(nk[0]==8 && nk[1]>0 && nk[1]%12==0 && nk[2]>0 && nk[0]+nk[1]+nk[2]==int(c.shapes[s].nodes.size()),
          str(nk[0])+" corner nodes, "+str(nk[1])+" on the 12 edges, "+str(nk[2])+" inside the faces (the face diagonals of the triangulation count as faces)");

    // the cube on the floor, and a second one on top of it, shifted to the side: they rest on their
    // corners and on the corners and edges of the other, the nodes inside the faces make no contacts
    dem_body &F = add(c,s,dem_vec(0.0,0.0,0.05));
    add(c,s,dem_vec(0.03,0.02,0.15));
    (void)F;
    c.initialize();
    run(c,2.0e-3,1500);
    check(std::fabs(c.bodies[0].x(2)-0.05)<3.0e-5 && std::fabs(c.bodies[1].x(2)-0.15)<6.0e-5 && std::fabs(c.bodies[1].x(0)-0.03)<1.0e-4 && c.kinetic_energy()<1.0e-10,
          "two STL cubes stacked, the upper one 30 and 20 mm to the side: z = "+str(c.bodies[0].x(2),6)+" and "+str(c.bodies[1].x(2),6)+" m (0.05, 0.15), "+str(c.ncontacts)+" contacts, kinetic energy "+str(c.kinetic_energy())+" J");
    int nplane=0;
    for(auto &C : c.contacts) if(C.b<0) ++nplane;
    check(nplane==4, "contacts with the floor: "+str(nplane)+" (the 4 corners)");

    // edge on edge: two fixed cubes turned by 45 deg about x (their top edges along x, at y = -20 and
    // +20 mm), and a cube turned by 45 deg about y lying with its lowest edge (along y) across them.
    // The two crossings lie between the nodes of all three edges
    {
        dem_core e;
        material(e,2650.0,0.5,0.0);
        int se = add_shape(e,S);
        dem_quat qx(Eigen::AngleAxisd(0.25*M_PI,dem_vec::UnitX())), qy(Eigen::AngleAxisd(0.25*M_PI,dem_vec::UnitY()));
        for(int k=0; k<2; ++k)
        {
            dem_body &B = add(e,se,dem_vec(0.0,k==0 ? -0.02 : 0.02,0.0));
            B.q = qx;
            B.fixed = true;
        }
        const double ztop = 0.1*std::sqrt(2.0);
        dem_body &U = add(e,se,dem_vec(0.0,0.0,ztop+1.0e-4));
        U.q = qy;
        e.initialize();
        double zmin = 1.0;
        int ncmax = 0;
        for(int n=0; n<200; ++n)
        {
            e.step(1.0e-3,nullptr);
            zmin = std::min(zmin,e.bodies[2].x(2));
            if(n>=100)
            ncmax = std::max(ncmax,e.ncontacts);
        }
        check(ztop-zmin<5.0e-5 && std::fabs(e.bodies[2].x(2)-ztop)<5.0e-5 && ncmax==2,
              "STL cube lying with an edge across the edges of two fixed cubes: lowest "+str(1000.0*(zmin-ztop),4)+" mm, after 0.2 s "+str(1000.0*(e.bodies[2].x(2)-ztop),4)+" mm from edge on edge (0.05), "+str(ncmax)+" contacts (2)");
    }

    // a shape that is not a polyhedron: the cube with a point 0.5 mm above the middle of one face (four
    // triangles 0.6 deg from the face, no sharp edges between them). That point has no corner node, and
    // only the support point holds it: the cube set with it on a fixed cube must not sink in
    {
        const std::string tent = "dem_core_test_tent.stl";
        std::vector<dem_vec> v;
        for(int k=0; k<8; ++k)
        v.push_back(dem_vec(k&1 ? 0.05 : -0.05,k&2 ? 0.05 : -0.05,k&4 ? 0.05 : -0.05));
        v.push_back(dem_vec(0.0,0.0,0.0505));
        const int f[14][3] = {{0,2,1},{1,2,3},{4,5,8},{5,7,8},{7,6,8},{6,4,8},{0,1,4},{1,5,4},{2,6,3},{3,6,7},{0,4,2},{2,4,6},{1,3,5},{3,7,5}};
        {
            std::ofstream o(tent);
            o<<std::setprecision(17)<<"solid tent\n";
            for(auto &t : f)
            {
                o<<"facet normal 0 0 0\nouter loop\n";
                for(int k=0; k<3; ++k) o<<"vertex "<<v[t[k]](0)<<" "<<v[t[k]](1)<<" "<<v[t[k]](2)<<"\n";
                o<<"endloop\nendfacet\n";
            }
            o<<"endsolid tent\n";
        }
        dem_core e;
        material(e,2650.0,0.5,0.0);
        int sc = add_shape(e,S);
        dem_shape T;
        T.build_mesh(tent,1.0,24);
        std::remove(tent.c_str());
        int st = add_shape(e,T);
        dem_body &F2 = add(e,sc,dem_vec(0.0,0.0,0.05));
        F2.fixed = true;
        dem_mat R; R = Eigen::AngleAxisd(M_PI,dem_vec::UnitX());
        R = R*e.shapes[st].frame;
        int low = 0;
        for(size_t k=0; k<e.shapes[st].vert.size(); ++k)
        if((R*e.shapes[st].vert[k])(2) < (R*e.shapes[st].vert[low])(2))
        low = int(k);
        dem_vec ylow = R*e.shapes[st].vert[low];
        dem_body &U = add(e,st,dem_vec(-ylow(0),-ylow(1),0.1+1.0e-4-ylow(2)));
        U.q = dem_quat(R);
        e.initialize();
        double worst = 0.0;
        for(int n=0; n<300; ++n)
        {
            e.step(1.0e-3,nullptr);
            const dem_body &B = e.bodies[1];
            worst = std::max(worst,-e.shapes[sc].sdf(B.x + B.q.toRotationMatrix()*e.shapes[st].vert[low] - dem_vec(0.0,0.0,0.05)));
        }
        check(c.shapes[s].polyhedron && !e.shapes[st].polyhedron && worst<5.0e-5,
              "cube: a polyhedron, the cube with the low point on a face: not one; set on that point on a fixed cube it goes in "+str(1000.0*worst,3)+" mm (0.05)");
    }
}

static void test_broad_phase()
{
    std::cout<<"broad phase: 3000 spheres of r = 5 mm, with and without one sphere of r = 0.5 m far away; clouds of mixed sizes"<<std::endl;
    double ms[2] = {0.0,0.0};
    int nc[2] = {0,0};
    for(int big=0; big<2; ++big)
    {
        dem_core c;
        material(c,2650.0,0.5,0.2);
        c.gravity.setZero();
        int s=sphere(c,0.005), sb=sphere(c,0.5);
        std::mt19937 rng(3);
        std::uniform_real_distribution<double> u(0.0,1.0);
        for(int k=0; k<3000; ++k)
        {
            double x=u(rng), y=u(rng), z=u(rng);
            add(c,s,0.5*dem_vec(x,y,z));
        }
        if(big) add(c,sb,dem_vec(5.0,5.0,5.0));
        c.initialize();
        // best of 5 steps
        ms[big]=1.0e30;
        for(int n=0; n<5; ++n)
        {
            auto t0 = std::chrono::steady_clock::now();
            c.step(1.0e-4,nullptr);
            ms[big] = std::min(ms[big],1000.0*std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
        }
        nc[big]=c.ncontacts;
    }
    check(nc[0]==nc[1] && nc[0]>0, "same contacts with the large sphere ("+str(nc[0])+")");
    check(ms[1]<1.5*ms[0], "time per step "+str(ms[0],3)+" ms without, "+str(ms[1],3)+" ms with the large sphere (factor "+str(ms[1]/ms[0],3)+", at most 1.5)");

    // contacts of the broad phase against all pairs: 20 clouds of spheres and boxes of four sizes
    int nbad=0, ntot=0, nlarge=0;
    for(int seed=0; seed<20; ++seed)
    {
        std::vector<uint64_t> keys[2];
        for(int bp=0; bp<2; ++bp)
        {
            dem_core c;
            material(c,2650.0,0.5,0.2);
            c.gravity.setZero();
            c.broadphase=bp;
            int sh[5] = {sphere(c,0.004), box(c,0.006,0.008,0.01), sphere(c,0.012), sphere(c,0.03), box(c,0.1,0.06,0.04)};
            std::mt19937 rng(100+seed);
            std::uniform_real_distribution<double> u(0.0,1.0);
            int N = 300 + 40*seed;
            double L = 0.011*cbrt(double(N))*(seed%2 ? 1.0 : 1.6);
            for(int k=0; k<N; ++k)
            {
                double q=u(rng);
                // seeds above 14: every third particle is large, so that the second grid is used
                int s = seed<15 ? (q<0.6 ? 0 : (q<0.9 ? 1 : (q<0.96 ? 2 : (q<0.99 ? 3 : 4)))) : (q<0.67 ? 0 : (q<0.9 ? 3 : 4));
                double x=u(rng), y=u(rng), z=u(rng);
                add(c,sh[s],L*dem_vec(x,y,z));
                if(bp==0 && s>=3) ++nlarge;
            }
            c.initialize();
            c.step(1.0e-6,nullptr);
            for(auto &C : c.contacts) keys[bp].push_back(C.key);
            std::sort(keys[bp].begin(),keys[bp].end());
        }
        ntot += keys[0].size();
        if(keys[0]!=keys[1] || keys[0].size()==0) ++nbad;
    }
    check(nbad==0, "20 clouds with four sizes ("+str(nlarge)+" large particles): the contacts of the broad phase are those of all pairs ("+str(ntot)+")");
}


// tall stacks at rest: the touching contacts of a face (gaps of +-1e-8 m) are active with the target 0,
// the box polygon keeps its corner numbers (warm start), the sticking contacts are solved exactly
// (dem_core::polish). Before: 20 boxes at the iteration limit in every step, 40 boxes drifting 0.3 mm
// sideways in 0.2 s; 20 cubes of 0.1 m at dt = 10 ms drifting 3 mm in 5 s
static void test_tall_stacks()
{
    struct spec {int n; double l, h, rho, dt, t;};
    for(const spec &sp : {spec{20,0.04,0.02,2500.0,1.0e-3,0.2}, spec{40,0.04,0.02,2500.0,1.0e-3,0.2}, spec{20,0.1,0.1,2650.0,1.0e-2,5.0}})
    {
        std::cout<<"stack of "<<sp.n<<" boxes "<<sp.l<<" x "<<sp.l<<" x "<<sp.h<<" m, mu = 0.5, dt = "<<sp.dt*1000.0<<" ms, "<<sp.t<<" s"<<std::endl;
        dem_core c;
        material(c,sp.rho,0.5,0.0);
        floor_plane(c);
        int s=box(c,sp.l,sp.l,sp.h);
        for(int n=0; n<sp.n; ++n) add(c,s,dem_vec(0.0,0.0,0.5*sp.h+sp.h*n));
        c.initialize();
        int nsteps = int(sp.t/sp.dt+0.5), ncap=0;
        double itsum=0.0;
        for(int n=0; n<nsteps; ++n)
        {
            c.step(sp.dt,nullptr);
            itsum += c.iterations;
            if(c.iterations>=c.maxiter) ++ncap;
        }
        const dem_body &T = c.bodies.back();
        double side=0.0;
        for(auto &B : c.bodies) side = std::max(side,B.x.head<2>().norm());
        double dz = T.x(2) - (0.5*sp.h+sp.h*(sp.n-1));
        check(ncap<=nsteps/10 && itsum/nsteps<100.0, "iterations: mean "+str(itsum/nsteps,3)+" (100), steps at the limit "+str(ncap)+" of "+str(nsteps)+" (10 %)");
        check(std::fabs(dz)<1.0e-5 && side<1.0e-5, "top box moved "+str(dz*1000.0,3)+" mm in z, largest sideways motion "+str(side*1000.0,3)+" mm (0.01 mm)");
    }
}

// steps of changing length (adaptive time step of the flow solver, changing number of substeps): the warm
// start is the force of the last step over the new step, not its impulse. Before: a stack at rest was
// solved in every step for an impulse error of the size of the change of the step (6 boxes, steps changing
// by 10 to 30 %: 305 sweeps per step with the sweeps alone, now 15)
static void test_changing_step()
{
    std::cout<<"stack of 6 boxes 0.04 x 0.04 x 0.02 m, mu = 0.5, steps of 0.8, 1.0, 1.2, 0.9, 1.1 ms in turn, 0.2 s"<<std::endl;
    dem_core c;
    material(c,2500.0,0.5,0.0);
    floor_plane(c);
    int s=box(c,0.04,0.04,0.02);
    for(int n=0; n<6; ++n) add(c,s,dem_vec(0.0,0.0,0.01+0.02*n));
    c.polishevery = 0;      // the sweeps alone: the exact solve of resting contacts would hide the warm start
    c.initialize();
    const double f[5] = {0.8,1.0,1.2,0.9,1.1};
    int ncap=0, nsteps=0;
    double itsum=0.0;
    for(double t=0.0; t<0.2; ++nsteps)
    {
        double dt = 1.0e-3*f[nsteps%5];
        c.step(dt,nullptr);
        t += dt;
        itsum += c.iterations;
        if(c.iterations>=c.maxiter) ++ncap;
    }
    double side=0.0;
    for(auto &B : c.bodies) side = std::max(side,B.x.head<2>().norm());
    double dz = c.bodies.back().x(2) - 0.11;
    check(ncap<=nsteps/10 && itsum/nsteps<100.0, "iterations: mean "+str(itsum/nsteps,3)+" (100), steps at the limit "+str(ncap)+" of "+str(nsteps)+" (10 %)");
    check(std::fabs(dz)<1.0e-5 && side<1.0e-5, "top box moved "+str(dz*1000.0,3)+" mm in z, largest sideways motion "+str(side*1000.0,3)+" mm (0.01 mm)");
}

// contact margin per pair (marginmode 1): a layer of 25 spheres at rest, 1 mm apart, and one sphere falling
// onto it at 3 m/s from far above. With one margin from the fastest particle every pair of neighbours in the
// layer is a contact (72 pairs that cannot touch); with the margin per pair only the 25 contacts with the
// floor remain until the sphere is within reach. The impact itself has the same depth in both.
static void test_pair_margin()
{
    std::cout<<"25 spheres (r = 10 mm) at rest on the floor, 1 mm apart, one sphere falling at 3 m/s from 0.5 m, dt = 2 ms"<<std::endl;
    int nc[2]; double pen[2], vout[2];
    for(int mode=1; mode>=0; --mode)
    {
        dem_core c;
        c.marginmode = mode;
        material(c,2500.0,0.5,0.2);
        floor_plane(c);
        int s=sphere(c,0.01);
        for(int i=0; i<5; ++i)
        for(int j=0; j<5; ++j)
        add(c,s,dem_vec(0.021*(i-2),0.021*(j-2),0.01));
        add(c,s,dem_vec(0.003,0.002,0.5),dem_vec(0.0,0.0,-3.0));
        c.initialize();
        run(c,2.0e-3,20);
        nc[mode] = c.contacts.size();
        pen[mode] = 0.0;
        for(int n=0; n<200; ++n) {c.step(2.0e-3,nullptr); pen[mode] = std::max(pen[mode],c.maxpen);}
        vout[mode] = 0.0;
        for(auto &B : c.bodies) vout[mode] = std::max(vout[mode],B.v.norm());
    }
    check(nc[1]==25 && nc[0]==97, "contacts while the sphere is far away: "+str(nc[1])+" (25), with one margin for the step "+str(nc[0])+" (97)");
    check(pen[1]<2.0e-4 && pen[0]<2.0e-4, "largest penetration during and after the impact: "+str(pen[1]*1000.0,3)+" mm, with one margin "+str(pen[0]*1000.0,3)+" mm (0.2 mm)");
    check(std::fabs(vout[1]-vout[0])<0.05*vout[0], "fastest sphere 0.4 s later: "+str(vout[1],3)+" m/s, with one margin "+str(vout[0],3)+" m/s (within 5 %)");
}

// flat on flat, sliding: a = g (sin - mu cos) whatever the two bodies are. A node inside a face of the lower
// body, in front of the sliding one, lies in the plane of its bottom face; the level set of the sliding body
// points sideways there, and the node was a contact it ran into (dem_shape::node_normal). Before: box on a
// box slab 43 % of the acceleration, STL cube on a box slab 85 %, cylinder on its end 54 %
static void test_sliding_on_faces()
{
    const double deg = 35.0, th = deg*PI/180.0, exact = 9.81*(sin(th)-0.5*cos(th));
    std::cout<<"sliding down a 35 deg slope, mu = 0.5, on a fixed slab 1.2 x 0.4 x 0.1 m: a = g (sin - mu cos) = "<<exact<<" m/s2"<<std::endl;
    write_box_stl("dem_core_test_slab.stl",1.2,0.4,0.1,0.0,dem_vec::Zero());
    write_box_stl("dem_core_test_cube40.stl",0.04,0.04,0.04,0.0,dem_vec::Zero());
    const char *ln[2] = {"box slab","STL slab"}, *un[3] = {"box 40 x 40 x 20 mm","STL cube of 40 mm","cylinder on its end (r 30, h 50 mm)"};
    for(int lo=0; lo<2; ++lo)
    for(int up=0; up<3; ++up)
    {
        dem_core c;
        material(c,2650.0,0.5,0.0);
        incline(c,th);
        int sl;
        if(lo==0) sl = box(c,1.2,0.4,0.1);
        else {dem_shape S; S.build_mesh("dem_core_test_slab.stl",1.0,32,0.0); sl = add_shape(c,S);}
        dem_body &P = add(c,sl,dem_vec(0.4,0.0,-0.05));
        P.fixed = true;
        int su;
        double h;
        if(up==0) {su = box(c,0.04,0.04,0.02); h = 0.01;}
        else if(up==1) {dem_shape S; S.build_mesh("dem_core_test_cube40.stl",1.0,32,0.0); su = add_shape(c,S); h = 0.02;}
        else {su = cylinder(c,0.03,0.05); h = 0.025;}
        add(c,su,dem_vec(0.0,0.0,h));
        c.initialize();
        double rise = 0.0;
        for(int n=0; n<400; ++n) {c.step(1.0e-3,nullptr); rise = std::max(rise,std::fabs(c.bodies[1].x(2)-h));}
        double a = c.bodies[1].v(0)/0.4;
        check(std::fabs(a/exact-1.0)<1.0e-3 && rise<1.0e-6, std::string(un[up])+" on the "+ln[lo]+": a = "+str(a,5)+" m/s2 (0.1 %), moved "+str(rise*1000.0,2)+" mm off the face (0.001)");
    }
    std::remove("dem_core_test_slab.stl");
    std::remove("dem_core_test_cube40.stl");
}

// a box resting on its face with a step larger than the box: the manifold reduction takes the points
// that touch first (the gravity of a step of 50 ms closes 21 mm, the nodes on the sides took the places
// of two corners and the box tipped over: +45 % velocity)
static void test_large_steps()
{
    std::cout<<"box 0.04 x 0.04 x 0.02 m on a 28 deg incline, mu = 0.5, large steps"<<std::endl;
    const double th = 28.0*PI/180.0;
    for(double dt : {1.0e-2,5.0e-2,1.0e-1})
    {
        dem_core c;
        material(c,2500.0,0.5,0.0);
        floor_plane(c);
        incline(c,th);
        add(c,box(c,0.04,0.04,0.02),dem_vec(0.0,0.0,0.01));
        c.initialize();
        int nsteps = int(0.5/dt+0.5);
        double qmax=0.0;
        for(int n=0; n<nsteps; ++n)
        {
            c.step(dt,nullptr);
            qmax = std::max(qmax,std::fabs(c.bodies[0].q.y()));
        }
        double a = c.bodies[0].v(0)/(nsteps*dt);
        double exact = 9.81*(sin(th)-0.5*cos(th));
        // the tilt follows the solver tolerance times the step: 1.7e-5 at 100 ms with the default of 1e-4
        // (0.002 deg; 3e-6 with 1e-5)
        check(std::fabs(a/exact-1.0)<1.0e-3 && qmax<5.0e-5 && std::fabs(c.bodies[0].x(2)-0.01)<1.0e-5,
              "dt = "+str(dt*1000.0)+" ms: a = "+str(a)+" m/s2 ("+str(exact)+"), largest |q_y| "+str(qmax,2)+", z = "+str(c.bodies[0].x(2),6)+" m");
    }
}

// cubes from 10 mm to 0.05 mm: two on a 20 deg slope stick, three bodies dropped on each other come to rest in
// contact. The allowed penetration of 1e-5 m for every size let the cubes of 0.05 mm sink into the floor by
// 0.67 of their size and left 0.15 of it between those of 0.1 mm (dem_core::initialize)
static void test_small_grains()
{
    std::cout<<"cubes from 10 mm to 0.05 mm (allowed penetration follows the size)"<<std::endl;
    for(double L : {1.0e-2,1.0e-3,1.0e-4,5.0e-5})
    {
        double T = sqrt(L/9.81), dt = T/20.0;
        dem_core c;
        material(c,2650.0,0.5,0.0);
        floor_plane(c);
        incline(c,0.35);
        int b = box(c,L,L,L);
        add(c,b,dem_vec(0.0,0.0,0.5*L));
        add(c,b,dem_vec(0.0,0.0,1.5*L));
        c.initialize();
        double pen = 0.0;
        for(int n=0; n<400; ++n)
        {
            c.step(dt,nullptr);
            pen = std::max(pen,c.maxpen);
        }

        dem_core d;
        material(d,2650.0,0.5,0.0);
        floor_plane(d);
        b = box(d,L,L,L);
        int s = sphere(d,0.5*L);
        add(d,b,dem_vec(0.0,0.0,1.5*L));
        add(d,b,dem_vec(0.2*L,0.1*L,3.0*L));
        add(d,s,dem_vec(0.1*L,0.0,4.5*L));
        d.initialize();
        run(d,dt,400);
        double drift = c.bodies[1].x(0)/L, z = d.bodies[2].x(2)/L;
        check(pen<0.02*L && std::fabs(drift)<1.0e-3 && std::fabs(z-2.5)<0.01,
              str(L*1000.0)+" mm: penetration "+str(pen/L,2)+" L, drift on the slope "+str(drift,2)+" L, top of the heap at "+str(z,4)+" L (2.5)");
    }
}

// STL files that are no closed surface are refused; vertices of a corner that differ by rounding are one vertex
static void test_stl_closed()
{
    std::cout<<"STL cube with a defect in the file"<<std::endl;
    const char *name[6] = {"closed","a triangle missing","a triangle turned","a triangle doubled","a corner moved in one triangle","corners off by 1.7e-9 m"};
    for(int k=0; k<6; ++k)
    {
        dem_shape b;
        b.build_box(0.02,0.02,0.02);
        std::vector<int> t = b.tri;
        if(k==1) t.resize(33);
        if(k==2) std::swap(t[0],t[1]);
        if(k==3) for(int q=0; q<3; ++q) t.push_back(b.tri[q]);
        {
            std::ofstream o("dem_test_closed.stl");
            o<<std::setprecision(17)<<"solid box\n";
            for(size_t q=0; q<t.size(); q+=3)
            {
                o<<"facet normal 0 0 0\nouter loop\n";
                for(size_t i=0; i<3; ++i)
                {
                    dem_vec x = b.vert[t[q+i]];
                    if(k==4 && q==0 && i==0) x(2) -= 0.004;
                    if(k==5 && q%6==0) x(0) += 1.7e-9;
                    o<<"vertex "<<x(0)<<" "<<x(1)<<" "<<x(2)<<"\n";
                }
                o<<"endloop\nendfacet\n";
            }
            o<<"endsolid box\n";
        }
        dem_shape S;
        bool ok = S.build_mesh("dem_test_closed.stl",1.0,24);
        std::remove("dem_test_closed.stl");
        if(k>=1 && k<=4)
        {
            check(!ok,std::string(name[k])+": refused");
            continue;
        }
        S.make_nodes(0.15*S.deq);
        check(ok && S.vert.size()==8 && S.edgens.size()==12 && S.polyhedron,
              std::string(name[k])+": "+str(S.vert.size())+" vertices, "+str(S.edgens.size())+" edges");
    }
}

// a box that lands on one edge and turns down onto its face: the contact places (6 per patch) were taken by the
// points of the edge on the floor, and the other edge, 0.02 to 0.2 mm above it, went up to 1.1 mm into the
// floor in one step (dem_core::complete)
static void test_landing_on_edge()
{
    std::cout<<"box 12 x 10 x 6 mm on one edge, the other edge comes down (dt = 6.7 ms)"<<std::endl;
    double lowest = 0.0;
    int most = 0;
    for(double h : {0.02e-3,0.05e-3,0.09e-3,0.2e-3})
    for(double w : {1.0,3.0,6.0})
    {
        dem_core c;
        material(c,2650.0,0.5,0.0);
        floor_plane(c);
        const double pen = 1.0e-4;
        dem_body &B = add(c,box(c,0.012,0.010,0.006),dem_vec(0.0,0.0,0.003-pen+0.5*(h+pen)));
        B.q = dem_quat(Eigen::AngleAxisd(-(h+pen)/0.012,dem_vec::UnitY()));
        B.w = dem_vec(0.0,w,0.0);
        c.initialize();
        for(int n=0; n<3; ++n)
        {
            c.step(6.7e-3,nullptr);
            most = std::max(most,c.ncontacts);
            for(const dem_vec &y : c.shapes[0].nodes)
            lowest = std::min(lowest,(c.bodies[0].x + c.bodies[0].R*y)(2));
        }
    }
    check(lowest>-1.2e-4,"lowest point "+str(lowest*1000.0,3)+" mm (-0.1 mm at the start), at most "+str(most)+" contacts");
}

// heaps of polyhedra with high restitution: rebounds that exclude each other must not throw a particle out
// (dem_core::solve_checked). Without the check the heaps 2, 4, 14, 17 and 21 had such a step
static void test_wedged_rebounds()
{
    std::cout<<"72 polyhedra dropped in a box, restitution 0.5 to 0.95: no particle is shot out"<<std::endl;
    double worst = 0.0;
    for(int seed : {4,17})
    {
        std::mt19937 g(seed);
        std::uniform_real_distribution<double> U(0.0,1.0);
        dem_core c;
        // tetrahedra of 12 and 6 mm, boxes
        const double v[4][3] = {{0,0,0},{0.012,0,0},{0.003,0.011,0},{0.004,0.003,0.01}};
        const int t[4][3] = {{0,2,1},{0,1,3},{1,2,3},{2,0,3}};
        for(double f : {1.0,0.5})
        {
            std::ofstream o("dem_test_tet.stl");
            o<<"solid s\n";
            for(auto &q : t)
            {
                o<<"facet normal 0 0 0\nouter loop\n";
                for(int i : q) o<<"vertex "<<f*v[i][0]<<" "<<f*v[i][1]<<" "<<f*v[i][2]<<"\n";
                o<<"endloop\nendfacet\n";
            }
            o<<"endsolid s\n";
            o.close();
            dem_shape S;
            S.build_mesh("dem_test_tet.stl",1.0,20);
            add_shape(c,S);
        }
        std::remove("dem_test_tet.stl");
        box(c,0.012,0.010,0.008);
        box(c,0.005,0.004,0.003);
        double mu = 0.3+0.7*U(g);
        double e = 0.5+0.45*U(g);
        material(c,2650.0,mu,e);
        for(int d=0; d<3; ++d)
        for(int s=0; s<2; ++s)
        {
            dem_plane p;
            p.n = dem_vec::Zero();
            p.n(d) = s ? -1.0 : 1.0;
            p.d = s ? -(d==2 ? 0.3 : 0.05) : 0.0;
            c.planes.push_back(p);
        }
        for(int k=0; k<8; ++k)
        for(int j=0; j<3; ++j)
        for(int i=0; i<3; ++i)
        {
            dem_body &B = add(c,int(4*U(g))%4,dem_vec(0.009+0.016*i,0.009+0.016*j,0.01+0.016*k));
            double q[4];
            for(double &x : q) x = U(g)-0.5;
            B.q = dem_quat(q[0],q[1],q[2],q[3]).normalized();
            for(int d=0; d<3; ++d) B.v(d) = U(g)-0.5;
        }
        c.initialize();
        for(int n=0; n<350; ++n)
        {
            double v0 = c.max_velocity();
            c.step(1.0e-3,nullptr);
            worst = std::max(worst,c.max_velocity()/(v0+0.02));
        }
    }
    check(worst<3.0,"largest velocity after a step at most "+str(worst,3)+" times that before it (3)");
}

// ---------------------------------------------------------------------------------------------
// hull of a floating body (6DOF): dem_shape::build_hull, dem_body::structure
// ---------------------------------------------------------------------------------------------

// the triangles of a box, every side in n x n squares
static void hull_box(std::vector<double> &xyz, std::vector<int> &group, const dem_vec &lo, const dem_vec &hi, int g, int n=1, bool turned=false)
{
    for(int d=0; d<3; ++d)
    for(int s=0; s<2; ++s)
    for(int i=0; i<n; ++i)
    for(int j=0; j<n; ++j)
    {
        const int a = (d+1)%3, b = (d+2)%3;
        auto P = [&](int k, int l)
        {
            dem_vec x;
            x(d) = s ? hi(d) : lo(d);
            x(a) = lo(a) + (hi(a)-lo(a))*double(i+k)/n;
            x(b) = lo(b) + (hi(b)-lo(b))*double(j+l)/n;
            return x;
        };
        dem_vec q[6] = {P(0,0),P(1,0),P(1,1),P(0,0),P(1,1),P(0,1)};
        if((s==0)!=turned)
        {
            std::swap(q[1],q[2]);
            std::swap(q[4],q[5]);
        }
        for(auto &x : q)
        for(int k=0; k<3; ++k)
        xyz.push_back(x(k));
        group.push_back(g);
        group.push_back(g);
    }
}

static double box_phi(const dem_vec &y, const dem_vec &lo, const dem_vec &hi)
{
    dem_vec q = (y-0.5*(lo+hi)).cwiseAbs() - 0.5*(hi-lo);
    return q.cwiseMax(0.0).norm() + std::min(q.maxCoeff(),0.0);
}

// a floating body in the core: mass, inertia of a box of that size
static int add_structure(dem_core &c, const dem_shape &S, const dem_vec &x, double m, const dem_vec &l)
{
    c.shapes.push_back(S);
    dem_body B;
    B.shape = int(c.shapes.size())-1;
    B.id = int(c.bodies.size());
    B.structure = true;
    B.x = x;
    B.m = m;
    B.Is = dem_mat::Zero();
    for(int d=0; d<3; ++d)
    B.Is(d,d) = m/12.0*(l((d+1)%3)*l((d+1)%3) + l((d+2)%3)*l((d+2)%3));
    c.bodies.push_back(B);
    return B.id;
}

static void test_hull()
{
    std::cout<<"hull of a floating body"<<std::endl;
    std::mt19937 g(5);
    std::uniform_real_distribution<double> U(-1.0,1.0);
    std::string err;

    // signed distance: a box, a hull of two boxes that touch, a box with a cavity
    for(int cs=0; cs<3; ++cs)
    {
        const dem_vec a0(-2,-1,-0.5), a1(2,1,0.5), b0(-1,-1,0.5), b1(0.5,1,1.0), h0(-1.8,-0.8,-0.3), h1(1.8,0.8,0.3);
        std::vector<double> xyz;
        std::vector<int> grp;
        hull_box(xyz,grp,a0,a1,0,cs==0 ? 5 : 1);
        if(cs==1) hull_box(xyz,grp,b0,b1,1);
        if(cs==2) hull_box(xyz,grp,h0,h1,0,3,true);
        dem_shape S;
        bool ok = S.build_hull(xyz,grp,0.1,err);
        double ephi = 0.0, egrad = 0.0;
        for(int n=0; n<20000 && ok; ++n)
        {
            dem_vec y(3.0*U(g),2.0*U(g),1.5*U(g));
            double ref = box_phi(y,a0,a1);
            if(cs==1) ref = std::min(ref,box_phi(y,b0,b1));
            if(cs==2) ref = std::max(ref,-box_phi(y,h0,h1));
            double p = S.sdf(y);
            ephi = std::max(ephi,fabs(p-ref));
            // the gradient leads to the surface
            egrad = std::max(egrad,fabs(S.sdf(y - p*S.sdf_grad(y))));
        }
        double vol = cs==0 ? 8.0 : (cs==1 ? 9.5 : 8.0-3.6*1.6*0.6);
        const char *nm[3] = {"box in 300 triangles","two boxes that touch","box with a cavity"};
        // (between the two boxes the closest triangle can lie on the common face)
        check(ok && ephi<1.0e-12 && (cs==1 || egrad<1.0e-9) && fabs(S.volume-vol)<1.0e-9,std::string(nm[cs])+": distance to "+str(ephi,2)+", volume "+str(S.volume));
    }

    // surfaces that are not closed
    {
        std::vector<double> xyz;
        std::vector<int> grp;
        hull_box(xyz,grp,dem_vec(-1,-1,-1),dem_vec(1,1,1),0,4);
        dem_shape S;
        std::vector<double> x1(xyz.begin()+9*32,xyz.end());
        std::vector<int> g1(grp.begin()+32,grp.end());
        bool one = S.build_hull(x1,g1,0.1,err);
        std::vector<double> x2(xyz.begin()+9*64,xyz.end());
        std::vector<int> g2(grp.begin()+64,grp.end());
        bool two = S.build_hull(x2,g2,0.1,err);
        std::vector<double> x3;
        std::vector<int> g3;
        hull_box(x3,g3,dem_vec(-1,-1,-1),dem_vec(1,1,1),0,2,true);
        bool turned = S.build_hull(x3,g3,0.1,err) && S.sdf(dem_vec::Zero())<-0.99;
        check(!one && !two,"box without one and without two opposite sides: rejected");
        check(turned,"box with all normals inward: turned round");
    }

    // a tray (box with a slot) held still: spheres, boxes and a cylinder come to rest on its deck, against its wall
    {
        dem_core c;
        std::vector<double> xyz;
        std::vector<int> grp;
        hull_box(xyz,grp,dem_vec(-2,-1,-0.5),dem_vec(2,1,0),0,6);
        hull_box(xyz,grp,dem_vec(-2.2,-1,-0.5),dem_vec(-2,1,0.6),1,2);
        dem_material M;
        M.friction = 0.4;
        c.mats.push_back(M);
        dem_shape S;
        S.build_hull(xyz,grp,0.02,err);
        int sp = sphere(c,0.1), bx = box(c,0.3,0.2,0.2), cy = cylinder(c,0.1,0.3);
        add(c,sp,dem_vec(-1.88,0,0.3));
        c.bodies.back().v = dem_vec(-0.5,0,0);
        add(c,bx,dem_vec(0,0,0.2));
        add(c,cy,dem_vec(1,0,0.25));
        add(c,bx,dem_vec(-0.5,0,0.4));
        c.bodies.back().q = dem_quat(Eigen::AngleAxisd(0.5,dem_vec(1,2,0.5).normalized()));
        // (tilted a little, so that the sphere stays at the wall)
        c.gravity = dem_vec(-1.0,0,-9.81);
        // half over the edge of the deck, its centroid outside: tilts over the edge
        add(c,bx,dem_vec(2.02,0.3,0.11));
        c.initialize();
        int st = add_structure(c,S,dem_vec::Zero(),1.0e30,dem_vec(4,2,0.5));
        c.bodies[st].mov.setZero();
        c.bodies[st].mow.setZero();
        double deep = 0.0;
        int two = 0;
        for(int n=0; n<1500; ++n)
        {
            c.step(1.0e-3,nullptr);
            deep = std::max(deep,c.maxpen);
            int k = 0;
            for(auto &C : c.contacts)
            if((C.a==0 || C.b==0) && C.P(0)>0.0)
            ++k;
            two = std::max(two,k);
        }
        double vm = 0.0;
        for(int n : {1,2,3})
        vm = std::max(vm,c.bodies[n].v.norm());
        check(fabs(c.bodies[0].x(2)-0.1)<1.0e-3 && fabs(c.bodies[1].x(2)-0.1)<1.0e-3 && fabs(c.bodies[2].x(2)-0.15)<1.0e-3 && vm<1.0e-3,
              "sphere, box and cylinder at rest on the deck: heights "+str(c.bodies[0].x(2))+" "+str(c.bodies[1].x(2))+" "+str(c.bodies[2].x(2))+", velocity "+str(vm,2));
        check(two==2,"a sphere in the corner of deck and wall has two contacts ("+str(two)+")");
        check(c.bodies[4].x(2)<-1.0,"a box half over the edge falls off (height "+str(c.bodies[4].x(2),3)+")");
        check(deep<2.0e-3,"deepest penetration "+str(deep,2));
    }

    // momentum: a heavy box and a sphere hit a free hull off its centre, without gravity
    {
        dem_core c;
        std::vector<double> xyz;
        std::vector<int> grp;
        hull_box(xyz,grp,dem_vec(-1,-0.5,-0.25),dem_vec(1,0.5,0.25),0,3);
        c.gravity.setZero();
        c.mats.push_back(dem_material());
        dem_shape S;
        S.build_hull(xyz,grp,0.05,err);
        int bx = box(c,0.4,0.4,0.4), sp = sphere(c,0.15);
        add(c,bx,dem_vec(0.8,0.1,0.7));
        c.bodies.back().v = dem_vec(0.2,0.1,-1.0);
        add(c,sp,dem_vec(-0.7,-0.3,-0.6));
        c.bodies.back().v = dem_vec(0,0.3,1.5);
        c.initialize();
        int st = add_structure(c,S,dem_vec::Zero(),400.0,dem_vec(2,1,0.5));
        auto mom = [&](dem_vec &p, dem_vec &l)
        {
            p.setZero();
            l.setZero();
            for(auto &B : c.bodies)
            {
                dem_mat I = B.structure ? B.Is : dem_mat(B.Ib.asDiagonal());
                dem_mat R = B.q.toRotationMatrix();
                p += B.m*B.v;
                l += B.x.cross(B.m*B.v) + R*I*R.transpose()*B.w;
            }
        };
        dem_vec p0,l0,p1,l1;
        mom(p0,l0);
        for(int n=0; n<800; ++n)
        {
            // the free rotation of the hull, in a run a part of the acceleration that the 6DOF module gives
            dem_body &H = c.bodies[st];
            dem_mat R = H.q.toRotationMatrix(), I = R*H.Is*R.transpose();
            H.alp = -I.inverse()*H.w.cross(I*H.w);
            c.step(1.0e-3,nullptr);
        }
        mom(p1,l1);
        check((p1-p0).norm()<1.0e-10*p0.norm() && c.bodies[st].v.norm()>0.01,"two impacts on a free hull: momentum changed by "+str((p1-p0).norm()/p0.norm(),2));
        check((l1-l0).norm()<1.0e-3*l0.norm(),"angular momentum changed by "+str((l1-l0).norm()/l0.norm(),2));
    }

    // a hull with a prescribed velocity pushes a box along the floor and lifts another one
    {
        dem_core c;
        std::vector<double> xyz;
        std::vector<int> grp;
        hull_box(xyz,grp,dem_vec(-0.5,-0.5,-0.1),dem_vec(0.5,0.5,0.1),0,1);
        c.mats.push_back(dem_material());
        c.planes.push_back(dem_plane());
        dem_shape S;
        S.build_hull(xyz,grp,0.02,err);
        int bx = box(c,0.2,0.2,0.2);
        add(c,bx,dem_vec(0.75,0,0.1));
        add(c,bx,dem_vec(-0.2,0,0.32));
        c.initialize();
        int st = add_structure(c,S,dem_vec(0,0,0.11),1.0e30,dem_vec(1,1,0.2));
        c.bodies[st].mov.setZero();
        c.bodies[st].mow.setZero();
        c.bodies[st].v = dem_vec(0.3,0,0);
        for(int n=0; n<2000; ++n)
        c.step(1.0e-3,nullptr);
        const dem_body &A = c.bodies[0], &B = c.bodies[1], &H = c.bodies[st];
        check(fabs(H.x(0)-0.6)<1.0e-9 && fabs(A.x(0)-H.x(0)-0.6)<1.0e-3 && fabs(A.v(0)-0.3)<1.0e-3,"moving wall: the box is pushed in front of it, distance "+str(A.x(0)-H.x(0)));
        check(fabs(B.x(2)-0.31)<1.0e-3 && fabs(B.v(0)-0.3)<1.0e-3,"and the box on it is carried along, slid "+str(H.x(0)-0.2-B.x(0),3)+" m (v^2/(2 mu g) = 0.0092)");
    }
}

// a sphere pressed into the inner corner of a fixed L-shaped STL (gravity at 45 deg to both faces) comes to rest on
// both faces. With one contact, to the nearest face, it went back and forth between them without end, 0.6 mm
// deep at dt = 10 ms (dem_shape::hollow_faces)
static void test_inner_corner()
{
    std::cout<<"sphere in the inner corner of an L-shaped STL"<<std::endl;
    const double p[6][2] = {{0,0},{0.014,0},{0.014,0.005},{0.005,0.005},{0.005,0.014},{0,0.014}};
    const int cap[4][3] = {{0,1,2},{0,2,3},{0,3,4},{0,4,5}};
    {
        std::ofstream o("dem_test_l.stl");
        o<<"solid l\n";
        auto facet = [&](int a, int b, int c)
        {
            o<<"facet normal 0 0 0\nouter loop\n";
            for(int i : {a,b,c}) o<<"vertex "<<p[i%6][0]<<" "<<(i/6)*0.03<<" "<<p[i%6][1]<<"\n";
            o<<"endloop\nendfacet\n";
        };
        for(auto &t : cap)
        {
            facet(t[0],t[1],t[2]);
            facet(t[0]+6,t[2]+6,t[1]+6);
        }
        for(int i=0; i<6; ++i)
        {
            int j = (i+1)%6;
            facet(i,i+6,j+6);
            facet(i,j+6,j);
        }
        o<<"endsolid l\n";
    }
    for(double r : {0.002,0.004})
    for(double dt : {1.0e-3,1.0e-2})
    {
        dem_core c;
        material(c,2650.0,0.3,0.2);
        dem_shape S;
        bool ok = S.build_mesh("dem_test_l.stl",1.0,32,r);
        int il = add_shape(c,S);
        int is = sphere(c,r);
        // the L in the place of the file: turned by its principal frame, its lowest corner at the origin
        dem_vec lo(1.0,1.0,1.0);
        for(const dem_vec &v : S.vert)
        lo = lo.cwiseMin(S.frame*v);
        dem_body &A = add(c,il,-lo);
        A.q = dem_quat(S.frame);
        A.fixed = true;
        add(c,is,dem_vec(0.0052+r,0.015,0.0062+r));
        c.gravity = 9.81*dem_vec(-sqrt(0.5),0.0,-sqrt(0.5));
        c.initialize();
        run(c,dt,500);
        double off = 0.0, vmax = 0.0;
        for(int n=0; n<100; ++n)
        {
            c.step(dt,nullptr);
            const dem_body &B = c.bodies[1];
            off = std::max(off,std::max(std::fabs(B.x(0)-0.005-r),std::fabs(B.x(2)-0.005-r)));
            vmax = std::max(vmax,B.v.norm());
        }
        check(ok && off<2.0e-5 && vmax<1.0e-6,"r = "+str(r*1000.0)+" mm, dt = "+str(dt*1000.0)+" ms: "+str(off*1000.0,2)
              +" mm off the two faces, "+str(vmax,2)+" m/s, "+str(c.ncontacts)+" contacts");
    }
    std::remove("dem_test_l.stl");
}

int main()
{
    test_bounce();
    test_incline();
    test_collisions();
    test_stack();
    test_tall_stacks();
    test_changing_step();
    test_pair_margin();
    test_large_steps();
    test_tunnelling();
    test_overlap();
    test_shapes();
    test_wet_fraction();
    test_curved_rest();
    test_free_rotation();
    test_curved_rolling();
    test_edge_edge();
    test_rolling_cylinder();
    test_box_drops();
    test_level_set_far();
    test_broad_phase();
    test_rolling_friction();
    test_wet_restitution();
    test_stl_orientation();
    test_stl_nodes();
    test_sliding_on_faces();
    test_small_grains();
    test_stl_closed();
    test_landing_on_edge();
    test_wedged_rebounds();
    test_hull();
    test_inner_corner();

    if(nfail)
    std::cout<<"FAILED: "<<nfail<<std::endl;
    else
    std::cout<<"all tests passed ("<<nxfail<<" known failures)"<<std::endl;
    return nfail ? 1 : 0;
}
