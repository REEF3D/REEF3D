/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"fnpf_ice.h"
#include"lexer.h"
#include"ghostcell.h"
#include<iomanip>
#include<algorithm>
#include<random>

// Ship in ice: hull with a sloping bow (hull after an obstacle in ice_floes.dat) and level ice (sheet).
//
// Hull. The waterline is the obstacle polygon, the bow surface below it falls off along straight buttocks
// with the stem angle phi to the horizontal, down to the draft T:
//     z = -min(T, xi*tan(phi)),   xi = distance ahead to the waterline along the heading.
// A waterline edge with the horizontal normal n has the slope tan(psi) = tan(phi)/(n.d), d the heading
// (Lindqvist 1989). The hull does not take part in the planar contact, it loads the ice from above.
//
// Level ice. The sheet is whole and held in place. It fails where the hull presses on it:
//   1. The hull crushes the ice edge: pressure sigma_c (A 398) on the contact band xi < h/tan(phi), normal to
//      the hull, plus friction mu. Connected parts of the band are one contact patch, a patch wider than two
//      breaking radii counts as several.
//   2. Radial cracks run from the contact point into the sheet and leave wedges on the elastic foundation of
//      the water. The wedges carry the vertical load (Nevel 1972, Lu et al. 2016, Cold Reg. Sci. Technol. 123)
//          P = (2m/6)*tan(theta/(2m))*sigma_f*h^2*(1.05 + 2.0*(r/l) + 0.5*(r/l)^3),   m = 2 per half plane
//      theta: angle of intact ice seen from the contact point (pi on a straight edge, less on a horn between
//      two earlier breaks), r: radius of the half disc with the contact area, l: characteristic length
//          l = (E*h^3/(12*(1-nu^2)*rho_w*g))^(1/4)   (A 397).
//      Under the load the edge sinks by w, the hull has to follow: the contact band starts at xi = w/tan(phi). The
//      crushing force on the band is in balance with the load P(w) that the wedges carry. From the solution for
//      wedges on deep water, with the inertia of the ice and of the water below it (potential flow), for a load that
//      grows linearly over the time t (since the first contact), T = sqrt(l/g):
//          w = P*(2.2 - 2.25*(r/l) + 0.9*(r/l)^2)/(4*rho_w*g*l^2) * s/f
//          s = 1 - exp(-0.7*t/T)              the sheet does not follow a fast load
//          f = 1 + 0.43*(r/l)*(t/T)^(-0.75)   and carries more, the bearing capacity P is multiplied by f
//      t >> T: the static solution (Nevel). A horn bends as the straight edge, the whole sheet is behind it.
//      The hull also pushes the ice ahead, with the thrust H = beta*P at the height e above the mid-plane. That lifts
//      the edge and presses the section together, the tension at the top is smaller. From the same solution
//          b = beta*h/l,  B = b*(e/h + 0.17),  q = (t/T)^(-0.75)
//          P is multiplied by C = 1 + 1.63*B*(1 + 0.5*q)*(1 + 1.8*B),   w by K = 1 - 0.75*b*e/h*(1 + 0.69*q)
//      small on a flat bow, large on a steep one and for a fast load.
//      Patches beside each other bend the same sheet. A load P lowers the edge at the distance x*l by
//          P*K/(rho_w*g*l^2) * 0.447*(1 - exp(-0.7*t/T))*exp(-(x/L)^1.6),   L = 1.8*(1 - exp(-0.95*(t/T)^0.5))
//      and adds the bending moment per width  P/C * 0.095*exp(-0.62*x)*exp(-(x/(3.1*(t/T)^0.5))^3)
//      (half-infinite plate on deep water), which is taken off sigma_f*h^2/6. Cracks between them are left out.
//   3. At P the wedges break along a circumferential crack at the breaking radius
//          R = C_l*C_v*l,   C_l = 0.8 - 0.7*(h/3)^0.4,   C_v = 1 - (v/(3*sqrt(g*h)))^0.7
//      (Zhou et al. 2020, J. Mar. Sci. Eng. 8, 179), v: speed of the hull. 3 to 5 wedges per half plane
//      (Lubbad and Loset 2011, Cold Reg. Sci. Technol. 65), crack angles and radius scatter by some 10 %.
//      The wedges become floes, the next contact finds the new, scalloped edge.
//      In the water they heave but do not roll and pitch, they are about as large as the cells.
//   4. Horns of the sheet that lose their connection to it come off as well.
//
//   5. The hull turns each piece about its far edge until it lies against the bow. Water runs onto the piece only
//      slowly, at speed its top stays dry and the whole hydrostatic pressure acts from below (ventilation). Force
//      at the hull from the balance of forces and moments on the piece (Lu et al. 2014, Cold Reg. Sci. Technol. 101,
//      Eqs. 17-19), l: length, D: width, theta: angle of the piece, d: length out of the water
//          moment:  a/6*rho_w*g*(l-d)^3*sin(theta) + (rho_w-rho_i)*g*h*(l-d)^2/2*cos(theta) = rho_i*g*h*d*(l-d/2)*cos(theta)
//          F = D*(a/2*rho_w*g*(l-d)^2*sin(theta)*cos(theta) + (rho_w-rho_i)*g*h*(l-d) - rho_i*g*h*d)
//      a = 0: the piece is flooded, a = 1: dry. The paper gives a = 1 above some 0.8 m/s and flooded pieces at
//      0.2 m/s; here a = min(1, Fr/Fr1), Fr = v/sqrt(g*h), Fr1 = 0.8/sqrt(g*1 m). The part with a = 0 is the
//      submersion resistance below, the difference is added.
//      A long piece breaks again where the stress 6*M/h^2 of the bending moment under these loads (their Eqs. 20,
//      21) reaches sigma_f, the part at the hull turns on.
//      The piece and the water at its lower side are brought to the speed of the hull normal to its surface, v*n1:
//      impulse M*v*n1, M = D*(rho_i*h*l + pi/8*rho_w*l^2) (added mass as Liu et al. 2006, ICETECH), spread over the
//      turning.
//
// Loose floes, L = sqrt(area) (Lu et al. 2016):
//      L <= l:        turned as under 5.
//      l < L <= 2*l:  cracks in two along the heading through the contact, at the load (rho_w-rho_i)*g*h*area/4
//      L > 2*l:       breaks in cusps like level ice, or splits as a whole if that load is lower (fnpf_ice_plate.cpp)
//
// Free ice is pressed down by the hull and slides along it: the buoyancy (rho_w - rho_i)*g*h acts normal to
// the hull, with friction. The work to bring the ice down to the draft and the friction on bow and bottom are
// the submersion resistance.
//
// In the list of floes the sheet is a set of convex parts with frozen = 1. They only describe its outline, the
// joints between them have no meaning for its strength.
//
// A sloping structure (cone) has the slope psi all around: tan(phi) = tan(psi)*(n.d) along the heading.
//
// Not included: waves and wake of the ship, bending of the sheet in waves, water resistance of the hull.

namespace
{
    typedef vector<double> dvec;

    // convex part of the sheet or broken piece in heading coordinates, counter-clockwise
    struct part
    {
        dvec x,y;
        double a=0.0, cx=0.0, cy=0.0, rb=0.0;
        double h=0.0;
        double rl=0.0, rn[2]={1.0,0.0}, rt=1.0, rz=0.0;     // turning: length, normal and slope of the hull, depth of the edge
        int slot=-1;        // index in the list of floes, -1: new
        int src=-1;         // floe with the ice properties
    };

    // contact patch of the hull on the edge of the sheet
    struct hull_contact
    {
        int sa=0, sb=0, sm=0;                               // strips, strip at the centre
        double h=0.0, l=0.0, R0=0.0, sf=0.0, tau=0.0;       // ice, loading time/sqrt(l/g)
        double cx=0.0, cy=0.0, r=0.0, w=0.0;                // contact point, radius/l, sink of the edge
        double Fa=0.0, Fb=0.0, Fv=0.0, Ac=0.0, Ab=0.0, zc=0.0;      // forces, area, its moment, depth of its centre
        double fd=1.0, C=1.0, K=1.0;                        // inertia and thrust, see 2. above
        int hold=1;
    };

    // influence of a patch on the edge of the sheet at the distance x (in l), loading time t (in sqrt(l/g)), see 2. above
    double edge_sink(double x, double t)
    {
        const double L=1.8*(1.0-exp(-0.95*sqrt(t)));
        return 0.447*(1.0-exp(-0.7*t))*exp(-pow(x/L,1.6));
    }

    double edge_moment(double x, double t)
    {
        return 0.095*exp(-0.62*x)*exp(-pow(x/(3.1*sqrt(t)),3.0));
    }

    void measure(part &q)
    {
        const int n=int(q.x.size());
        double A=0.0,X=0.0,Y=0.0;
        for(int i=0; i<n; ++i)
        {
        const int j=(i+1)%n;
        const double c = q.x[i]*q.y[j]-q.x[j]*q.y[i];
        A += 0.5*c;
        X += (q.x[i]+q.x[j])*c;
        Y += (q.y[i]+q.y[j])*c;
        }
        q.a = A;
        if(A>1.0e-12)
        {
        q.cx = X/(6.0*A);
        q.cy = Y/(6.0*A);
        }
        q.rb = 0.0;
        for(int i=0; i<n; ++i)
        q.rb = MAX(q.rb, sqrt(pow(q.x[i]-q.cx,2.0)+pow(q.y[i]-q.cy,2.0)));
    }

    double polygon_area(const dvec &x, const dvec &y)
    {
        double A=0.0;
        const int n=int(x.size());
        for(int i=0; i<n; ++i)
        {
        const int j=(i+1)%n;
        A += 0.5*(x[i]*y[j]-x[j]*y[i]);
        }
        return A;
    }

    bool inside(const part &q, double x, double y)
    {
        if(pow(x-q.cx,2.0)+pow(y-q.cy,2.0) > q.rb*q.rb)
        return false;
        const int n=int(q.x.size());
        for(int i=0; i<n; ++i)
        {
        const int j=(i+1)%n;
        if((q.x[j]-q.x[i])*(y-q.y[i]) - (q.y[j]-q.y[i])*(x-q.x[i]) < 0.0)
        return false;
        }
        return true;
    }

    double distance(const part &q, double x, double y)
    {
        return sqrt(pow(q.cx-x,2.0)+pow(q.cy-y,2.0));
    }

    // interval of the polygon (a,b) on the line b = s, q1: edge at the upper end
    bool range(const dvec &a, const dvec &b, double s, double &a0, double &a1, int &q1)
    {
        const int n=int(a.size());
        a0=1.0e20; a1=-1.0e20; q1=-1;
        for(int q=0; q<n; ++q)
        {
            const int q2=(q+1)%n;
            if((b[q]<=s && b[q2]>s) || (b[q]>s && b[q2]<=s))
            {
            const double x = a[q] + (s-b[q])/(b[q2]-b[q])*(a[q2]-a[q]);
            if(x<a0) a0=x;
            if(x>a1) {a1=x; q1=q;}
            }
        }
        return q1>=0;
    }

    // length of the common edge of two parts
    double common_edge(const part &p, const part &q)
    {
        double L=0.0;
        const int n=int(p.x.size()), m=int(q.x.size());
        for(int i=0; i<n; ++i)
        {
            const int j=(i+1)%n;
            double ex=p.x[j]-p.x[i], ey=p.y[j]-p.y[i];
            const double len=sqrt(ex*ex+ey*ey);
            if(len<1.0e-9)
            continue;
            ex/=len;
            ey/=len;
            for(int k=0; k<m; ++k)
            {
            const int r=(k+1)%m;
            const double d0 = -ey*(q.x[k]-p.x[i])+ex*(q.y[k]-p.y[i]);
            const double d1 = -ey*(q.x[r]-p.x[i])+ex*(q.y[r]-p.y[i]);
            if(fabs(d0)>1.0e-5 || fabs(d1)>1.0e-5)
            continue;
            const double t0 = ex*(q.x[k]-p.x[i])+ey*(q.y[k]-p.y[i]);
            const double t1 = ex*(q.x[r]-p.x[i])+ey*(q.y[r]-p.y[i]);
            L += MAX(0.0, MIN(len,MAX(t0,t1)) - MAX(0.0,MIN(t0,t1)));
            }
        }
        return L;
    }

    double breaking_radius(double h, double l, double v, double grav)
    {
        const double Cl = MAX(0.1, 0.8 - 0.7*pow(h/3.0,0.4));
        const double Cv = MAX(0.2, 1.0 - pow(v/(3.0*sqrt(grav*h)),0.7));
        return Cl*Cv*l;
    }

    // force per width at the hull on a piece turned by th, ventilation a (5. above); if asked for the largest
    // bending moment per width and its distance from the hull
    double turning_force(double th, double l, double h, double a, double rhoi, double rhow, double g, double *Mmax=nullptr, double *xmax=nullptr)
    {
        const double sn=sin(th), cs=cos(th), qb=(rhow-rhoi)*g*h, qw=rhoi*g*h;
        double lo=0.0, hi=l;
        for(int n=0; n<40; ++n)
        {
        const double d=0.5*(lo+hi), s=l-d;
        if(a/6.0*rhow*g*s*s*s*sn + 0.5*qb*s*s*cs > qw*d*(l-0.5*d)*cs)
        lo=d;
        else
        hi=d;
        }
        const double d=0.5*(lo+hi), s=l-d;
        if(Mmax!=nullptr)
        {
        *Mmax=0.0;
        for(int n=1; n<40; ++n)
        {
        const double x=s*n/40.0, r=s-x;
        const double M=fabs(a/6.0*rhow*g*r*r*r*sn + 0.5*qb*r*r*cs - qw*d*(l-0.5*d-x)*cs);
        if(M>*Mmax)
        {
        *Mmax=M;
        *xmax=x;
        }
        }
        }
        return 0.5*a*rhow*g*s*s*sn*cs + qb*s - qw*d;
    }
}

double fnpf_ice::hull_speed() const
{
    double v=0.0;
    for(const auto &fl : floe)
    if(fl.type==1 && fl.Th>0.0)
    v = MAX(v, sqrt(fl.v[0]*fl.v[0] + fl.v[1]*fl.v[1]));
    return v;
}

double fnpf_ice::ice_length(double h) const
{
    // characteristic length of the ice plate on water
    const double E = Emod>0.0 ? Emod : 5.0e9;
    return pow(E*h*h*h/(12.0*(1.0-nu*nu)*rhow*g),0.25);
}

void fnpf_ice::sheet(lexer *p, double xs, double xe, double ys, double ye, double h, double rho, int seed)
{
    if(is2D || xe<=xs || ye<=ys || h<=0.0)
    {
    cout<<"FNPF ice: sheet needs a 3D domain, xe > xs, ye > ys and h > 0, ignored"<<endl;
    return;
    }

    if(p->A398<=0.0 || Emod<=0.0)
    cout<<"FNPF ice: warning, the sheet needs the crushing strength (A 398 > 0) and E (A 397 > 0)"<<endl;

    const double l = ice_length(h);
    const double R = breaking_radius(h,l,hull_speed(),g);

    // the sheet is stored in blocks of about 4 R, so that a crack only touches the ones near it; the joints
    // are shifted at random off the sample points of the footprint
    const int nx = MAX(1,int((xe-xs)/(4.0*R)));
    const int ny = MAX(1,int((ye-ys)/(4.0*R)));
    mt19937 gen(seed);
    uniform_real_distribution<double> U(-0.2,0.2);

    vector<double> gx(nx+1), gy(ny+1);
    for(int n=0; n<=nx; ++n)
    gx[n] = xs + (xe-xs)*(double(n) + (n>0 && n<nx ? U(gen) : 0.0))/double(nx);
    for(int n=0; n<=ny; ++n)
    gy[n] = ys + (ye-ys)*(double(n) + (n>0 && n<ny ? U(gen) : 0.0))/double(ny);

    vector<double> px,py;
    for(int n=0; n<nx; ++n)
    for(int m=0; m<ny; ++m)
    {
        px = {gx[n],gx[n+1],gx[n+1],gx[n]};
        py = {gy[m],gy[m],gy[m+1],gy[m+1]};
        add_polygon(p,px,py,h,0);
        floe.back().rho = rho;
        geometry(floe.back());
        place(p,floe.back(),floe.back().x[0],floe.back().x[1],0.0,0.0,0.0,0.0);
        floe.back().frozen = 1;
        floe.back().seed = seed;
    }

    cout<<"FNPF ice: level ice sheet, h = "<<h<<" m, characteristic length "<<l<<" m, breaking radius "<<R<<" m"<<endl;

    if(dxmean<2.0*h)
    cout<<"FNPF ice: warning, cell size "<<dxmean<<" m below twice the ice thickness: the surface gets steep in the gaps"
        <<" between broken pieces, dx >= "<<2.0*h<<" m is recommended"<<endl;
}

void fnpf_ice::sheet_fracture(lexer *p, const fnpf_ice_floe &hl, int plate, double speed, double smin, double ds, const vector<double> &xf, const vector<double> &xr,
                              const vector<double> &na, const vector<double> &nb, const vector<double> &tp, double *Fbr)
{
    // Rank 0. Heading coordinates (a ahead, b to the left), origin at the hull centre at t^n+1. xf, xr, na, nb:
    // front, rear and front normal of the waterline on the strips b = smin + (s+1/2)*ds, tp: slope along the heading.
    // plate: 0 the fixed sheet, > 0 a large loose floe; speed: of the hull relative to it.
    // Fbr: force on the hull (world), its moment about the hull centre, largest load against the heading, contact point
    const double dt = p->dt;
    const double dx = hl.hd[0], dy = hl.hd[1];
    const int ns = int(xf.size());
    const double smax = smin + ns*ds;
    const double tphi = *min_element(tp.begin(),tp.end());

    // upper limit of the sink of the edge of the sheet before it breaks
    auto sink_limit = [&](double sf, double h)
    {
        const double l=ice_length(h);
        return sf*h*h/(rhow*g*l*l);
    };

    double bow=-1.0e20, shoulder=1.0e20, hmin=1.0e20, hmax=0.0;
    for(int s=0; s<ns; ++s)
    {
    bow = MAX(bow,xf[s]);
    shoulder = MIN(shoulder,xf[s]);
    }

    // parts of the sheet near the bow
    vector<part> S;
    for(int pass=0; pass<2; ++pass)
    for(size_t f=0; f<floe.size(); ++f)
    {
        const fnpf_ice_floe &fl = floe[f];
        if(fl.type!=0 || fl.frozen==0 || fl.plate!=plate)
        continue;
        if(pass==0)
        {
        hmin = MIN(hmin,fl.h);
        hmax = MAX(hmax,fl.h);
        continue;
        }
        const double reach = 6.0*breaking_radius(hmax,ice_length(hmax),speed,g) + speed*dt + fl.rbound;
        const double ca =  dx*(fl.x[0]-hl.x[0]) + dy*(fl.x[1]-hl.x[1]);
        const double cb = -dy*(fl.x[0]-hl.x[0]) + dx*(fl.x[1]-hl.x[1]);
        if(ca>bow+reach || ca<shoulder-hmax/tphi-reach || cb<smin-reach || cb>smax+reach)
        continue;

        part q;
        const int nv=int(fl.bx.size());
        q.x.resize(nv);
        q.y.resize(nv);
        for(int n=0; n<nv; ++n)
        {
        const double rx = fl.q[0]*fl.q[0]*fl.bx[n] - fl.q[3]*fl.q[3]*fl.bx[n] - 2.0*fl.q[0]*fl.q[3]*fl.by[n];
        const double ry = fl.q[0]*fl.q[0]*fl.by[n] - fl.q[3]*fl.q[3]*fl.by[n] + 2.0*fl.q[0]*fl.q[3]*fl.bx[n];
        q.x[n] = ca + dx*rx + dy*ry;
        q.y[n] = cb - dy*rx + dx*ry;
        }
        measure(q);
        q.h = fl.h;
        q.slot = q.src = int(f);
        S.push_back(q);
    }

    if(S.empty())
    return;

    // the load builds up over a few centimetres of travel: substeps of 0.02 h at most
    const int nsb = MIN(50,MAX(1,int(ceil(speed*dt/(0.02*hmin)))));

    vector<part> piece;         // broken off in this step
    vector<int> gone;           // slots of sheet parts that were cut
    vector<double> len(ns), mid(ns), hs(ns);
    vector<double> aa,bb,px,py,ox,oy,qx,qy;
    vector<hull_contact> patch;

    // crushing force and contact area of a patch with the edge of the sheet lowered by w
    auto crush = [&](hull_contact &c, double w)
    {
        c.Fa=c.Fb=c.Fv=c.Ac=c.Ab=c.zc=0.0;
        for(int t=c.sa; t<c.sb; ++t)
        {
        const double le=MIN(c.h/tp[t],len[t]-w/tp[t]);
        if(le<=0.0)
        continue;
        const double sl=sqrt(na[t]*na[t]+tp[t]*tp[t]);
        const double cpsi=na[t]/sl, spsi=tp[t]/sl;
        const double n1=na[t]*spsi, n2=nb[t]*spsi, n3=-cpsi;
        const double dA=le*ds, N=p->A398*dA/cpsi;
        const double un=speed*n1;
        const double ta=speed-un*n1, tb=-un*n2, tz=-un*n3;
        const double tl=sqrt(ta*ta+tb*tb+tz*tz);
        const double fr = tl>1.0e-10 ? hl.muh*N/tl : 0.0;
        c.Fa += N*n1 + fr*ta;
        c.Fb += N*n2 + fr*tb;
        c.Fv -= N*n3 + fr*tz;
        c.Ac += dA;
        c.Ab += dA*(smin+(t+0.5)*ds);
        c.zc += dA*0.5*le*tp[t];
        }
        if(c.Ac>0.0)
        c.zc/=c.Ac;
    };

    // horizontal thrust of the hull at the patch: larger bearing capacity, smaller sink
    auto thrust = [&](hull_contact &c)
    {
        c.C=c.K=1.0;
        if(c.Fv<=0.0)
        return;
        const double b=sqrt(c.Fa*c.Fa+c.Fb*c.Fb)/c.Fv*c.h/c.l;
        const double e=MAX(0.0,0.5-c.zc/c.h);
        const double q=pow(c.tau,-0.75);
        const double B=b*(e+0.17);
        c.C = 1.0 + 1.63*B*(1.0+0.5*q)*(1.0+1.8*B);
        c.K = MAX(0.3,1.0-0.75*b*e*(1.0+0.69*q));
    };

    for(int sub=0; sub<nsb; ++sub)
    {
        const double X = -speed*dt*(1.0-double(sub+1)/double(nsb));

        // contact band of the strips
        for(int s=0; s<ns; ++s)
        len[s]=mid[s]=hs[s]=0.0;

        for(const auto &q : S)
        {
            const int nv=int(q.x.size());
            const double wm=sink_limit(floe[q.src].sigf,q.h);
            const double band=(q.h+wm)/tphi;
            double bmin=1.0e20,bmax=-1.0e20,amin=1.0e20,amax=-1.0e20;
            for(int n=0; n<nv; ++n)
            {
            bmin=MIN(bmin,q.y[n]);
            bmax=MAX(bmax,q.y[n]);
            amin=MIN(amin,q.x[n]);
            amax=MAX(amax,q.x[n]);
            }
            if(amin>X+bow || amax<X+shoulder-band)
            continue;

            const int s0=MAX(0,int((bmin-smin)/ds-0.5)), s1=MIN(ns-1,int((bmax-smin)/ds+0.5));
            for(int s=s0; s<=s1; ++s)
            {
                double a0,a1;
                int q1;
                if(!range(q.x,q.y,smin+(s+0.5)*ds,a0,a1,q1))
                continue;
                const double o1=MAX(a0,X+MAX(xr[s],xf[s]-(q.h+wm)/tp[s])), o2=MIN(a1,X+xf[s]);
                if(o2<=o1)
                continue;
                len[s]+=o2-o1;
                mid[s]+=(o2-o1)*0.5*(o1+o2);
                hs[s] =q.h;
            }
        }

        // contact patches
        patch.clear();
        int s=0;
        while(s<ns)
        {
            if(len[s]<=0.0)
            {
            ++s;
            continue;
            }
            int e=s;
            while(e+1<ns && len[e+1]>0.0)
            ++e;

            hull_contact c;
            c.h=hs[(s+e)/2];
            c.l=ice_length(c.h);
            c.R0=breaking_radius(c.h,c.l,speed,g);
            const int nst=e-s+1;
            const int np=MAX(1,int(ceil(nst*ds/(2.0*c.R0))));

            for(int n=0; n<np; ++n)
            {
                c.sa=s+nst*n/np;
                c.sb=s+nst*(n+1)/np;
                crush(c,0.0);
                if(c.Ac<=0.0)
                continue;

                // contact point: on the ice edge at the centre of the patch
                c.cy=c.Ab/c.Ac;
                c.sm=MIN(c.sb-1,MAX(c.sa,int((c.cy-smin)/ds)));
                for(int t=c.sa; t<c.sb && len[c.sm]<=0.0; ++t)
                c.sm=t;
                c.cx=mid[c.sm]/len[c.sm]-0.5*len[c.sm];

                double dm=1.0e20;
                for(const auto &q : S)
                {
                const double d=distance(q,c.cx,c.cy)-q.rb;
                if(d<dm)
                {
                dm=d;
                c.sf=floe[q.src].sigf;
                }
                }

                double lm=0.0;
                for(int t=c.sa; t<c.sb; ++t)
                lm=MAX(lm,len[t]);
                c.tau=MAX(lm/MAX(speed,1.0e-10)/sqrt(c.l/g),1.0e-3);
                c.w=c.Fv=0.0;
                c.C=c.K=c.fd=1.0;
                c.hold=1;
                patch.push_back(c);
            }
            s=e+1;
        }

        // sink of the edge at all patches: balance of the crushing forces and the load on the sheet
        const int nsweep = patch.size()>1 ? 10 : 1;
        for(int sw=0; sw<nsweep; ++sw)
        for(auto &c : patch)
        {
            double wn=0.0;
            for(const auto &q : patch)
            if(&q!=&c)
            wn += q.Fv*q.K*edge_sink(sqrt(pow(q.cx-c.cx,2.0)+pow(q.cy-c.cy,2.0))/q.l,q.tau)/(rhow*g*q.l*q.l);

            const double lag=1.0-exp(-0.7*c.tau);
            double wlo=wn, whi=wn+sink_limit(c.sf,c.h);
            for(int it=0; it<26; ++it)
            {
            c.w=0.5*(wlo+whi);
            crush(c,c.w);
            c.r=sqrt(2.0*c.Ac/PI)/c.l;
            const double r1=MIN(c.r,0.5);
            c.fd=1.0+0.43*r1*pow(c.tau,-0.75);
            thrust(c);
            if(wn + c.Fv*c.K*(2.2-2.25*r1+0.9*r1*r1)*lag/(c.fd*4.0*rhow*g*c.l*c.l) > c.w)
            wlo=c.w;
            else
            whi=c.w;
            }
        }

        sort(patch.begin(),patch.end(),[](const hull_contact &a, const hull_contact &b) {return a.Fv>b.Fv;});

        // the patch with the largest load breaks the ice first
        for(auto &c : patch)
        {
                const int sm=c.sm;
                const double h=c.h, l=c.l, R0=c.R0, cx=c.cx, cy=c.cy, w=c.w;
                const double Fa=c.Fa, Fb=c.Fb, Fv=c.Fv;

                vector<int> loc;
                for(size_t i=0; i<S.size(); ++i)
                if(distance(S[i],cx,cy)<S[i].rb+4.5*R0)
                loc.push_back(int(i));

                // directions with intact ice around the contact point
                const int nd=72;
                vector<char> ice(nd,0);
                int cnt=0;
                for(int d=0; d<nd; ++d)
                {
                    const double q=2.0*PI*d/double(nd);
                    const double x=cx+0.6*R0*cos(q), y=cy+0.6*R0*sin(q);
                    for(int i : loc)
                    if(inside(S[i],x,y))
                    {
                    ice[d]=1;
                    ++cnt;
                    break;
                    }
                }

                const double theta = MIN(PI,2.0*PI*cnt/double(nd));
                const int m = MAX(1,int(ceil(2.0*theta/PI-1.0e-9)));
                const double wedge = 2.0*m*tan(theta/(2.0*m));

                // bending moment from the patches beside it, against the strength
                double mn=0.0;
                for(const auto &q : patch)
                if(&q!=&c && q.hold)
                mn += q.Fv/q.C*edge_moment(sqrt(pow(q.cx-cx,2.0)+pow(q.cy-cy,2.0))/q.l,q.tau);

                const double Pf = wedge/6.0*c.sf*h*h*(1.05 + 2.0*c.r + 0.5*c.r*c.r*c.r)*c.fd*c.C*MAX(0.1,1.0-6.0*mn/(c.sf*h*h));

                double fac=1.0;

                if(Fv>=Pf)
                {
                fac = Fv>0.0 ? Pf/Fv : 0.0;            // the load does not exceed the bearing capacity
                c.hold=0;
                ++nbreak;

                // random scatter of the cracks: reproducible, also after a restart
                mt19937 gen(floe[S[loc.empty() ? 0 : loc[0]].src].seed + 7919*nbreak);
                uniform_real_distribution<double> U(-1.0,1.0);

                // circumferential crack: convex polygon at the breaking radius
                part disc;
                {
                const int nv=14;
                const double rot=PI*U(gen), Rc=R0*(1.0+0.12*U(gen));
                for(int i=0; i<nv; ++i)
                {
                const double q=rot+2.0*PI*(i+0.25*U(gen))/double(nv);
                const double rd=Rc*(1.0+0.08*U(gen));
                disc.x.push_back(cx+rd*cos(q));
                disc.y.push_back(cy+rd*sin(q));
                }
                convex_hull(disc.x,disc.y);
                }

                // radial cracks over the largest arc of intact ice, further rays close the circle
                int bi=0,bl=0;
                if(cnt==nd)
                bl=nd;
                else
                for(int d=0; d<nd; ++d)
                if(ice[d] && !ice[(d+nd-1)%nd])
                {
                int c=0;
                while(c<nd && ice[(d+c)%nd])
                ++c;
                if(c>bl)
                {
                bl=c;
                bi=d;
                }
                }
                const double al=2.0*PI*(bi-0.5)/double(nd), Th=2.0*PI*MAX(bl,1)/double(nd);
                int nw=MAX(1,int(Th/PI*(4.0+1.5*U(gen))+0.5));
                if(Th/nw>2.6)
                nw=int(Th/2.6)+1;
                vector<double> ray;
                for(int i=0; i<=nw; ++i)
                ray.push_back(al + Th*(i + (i>0 && i<nw ? 0.25*U(gen) : 0.0))/double(nw));
                const double rest=2.0*PI-Th;
                const int nrest=int(ceil(rest/2.4));
                for(int i=1; i<nrest; ++i)
                ray.push_back(al+Th+rest*i/double(nrest));

                // cut: the sheet keeps the parts outside the circumferential crack
                const int nray=int(ray.size());
                vector<dvec> wx(nray),wy(nray);
                vector<double> wa(nray,0.0);
                vector<part> add;
                vector<char> dead(S.size(),0);
                double broken=0.0;

                for(int i : loc)
                {
                    if(distance(S[i],cx,cy)>S[i].rb+1.3*R0)
                    continue;
                    px=S[i].x;
                    py=S[i].y;
                    vector<part> outs;
                    const int nv=int(disc.x.size());
                    for(int k=0; k<nv && px.size()>2; ++k)
                    {
                        const int k2=(k+1)%nv;
                        const double ex=disc.x[k2]-disc.x[k], ey=disc.y[k2]-disc.y[k];
                        const double le=sqrt(ex*ex+ey*ey);
                        if(le<1.0e-9)
                        continue;
                        const double nx=ey/le, ny=-ex/le, sd=nx*disc.x[k]+ny*disc.y[k];
                        clip_halfplane(px,py,nx,ny,sd,-1.0,ox,oy);
                        if(ox.size()>2 && polygon_area(ox,oy)>1.0e-5)
                        {
                        part o;
                        o.x=ox;
                        o.y=oy;
                        o.h=S[i].h;
                        o.src=S[i].src;
                        measure(o);
                        outs.push_back(o);
                        }
                        clip_halfplane(px,py,nx,ny,sd,1.0,ox,oy);
                        px.swap(ox);
                        py.swap(oy);
                    }
                    if(px.size()<3 || polygon_area(px,py)<1.0e-4)
                    continue;

                    dead[i]=1;
                    if(S[i].slot>=0)
                    gone.push_back(S[i].slot);
                    add.insert(add.end(),outs.begin(),outs.end());

                    for(int k=0; k<nray; ++k)
                    {
                        const double r0=ray[k], r1 = k+1<nray ? ray[k+1] : ray[0]+2.0*PI;
                        clip_halfplane(px,py, sin(r0),-cos(r0), sin(r0)*cx-cos(r0)*cy,1.0,ox,oy);
                        if(ox.size()<3)
                        continue;
                        clip_halfplane(ox,oy,-sin(r1), cos(r1),-sin(r1)*cx+cos(r1)*cy,1.0,qx,qy);
                        const double A = qx.size()>2 ? polygon_area(qx,qy) : 0.0;
                        if(A<1.0e-6)
                        continue;
                        wa[k]+=A;
                        wx[k].insert(wx[k].end(),qx.begin(),qx.end());
                        wy[k].insert(wy[k].end(),qy.begin(),qy.end());
                    }
                }

                const int src0 = S[loc[0]].src;
                const size_t np0=piece.size();

                // broken piece: convex hull of its parts, shrunk to their area. Slivers are crushed ice.
                auto make_piece = [&](dvec &x, dvec &y, double A)
                {
                    part q;
                    q.x=x;
                    q.y=y;
                    convex_hull(q.x,q.y);
                    if(q.x.size()<3)
                    return;
                    measure(q);
                    broken+=A;
                    double wmin=1.0e20;
                    const int nv=int(q.x.size());
                    for(int i=0; i<nv; ++i)
                    {
                    const int j=(i+1)%nv;
                    const double ex=q.x[j]-q.x[i], ey=q.y[j]-q.y[i], le=sqrt(ex*ex+ey*ey);
                    if(le<1.0e-9)
                    continue;
                    double dm=0.0;
                    for(int k=0; k<nv; ++k)
                    dm=MAX(dm,(-ey*(q.x[k]-q.x[i])+ex*(q.y[k]-q.y[i]))/le);
                    wmin=MIN(wmin,dm);
                    }
                    if(A<0.25*h*h || wmin*A/q.a<0.3*h)
                    {
                    Arubble+=A;
                    return;
                    }
                    const double z=sqrt(A/q.a);
                    for(int i=0; i<nv; ++i)
                    {
                    q.x[i]=q.cx+z*(q.x[i]-q.cx);
                    q.y[i]=q.cy+z*(q.y[i]-q.cy);
                    }
                    q.h=h;
                    q.src=src0;
                    measure(q);
                    // the piece turns about its far edge
                    double far=0.0;
                    for(int i=0; i<nv; ++i)
                    far=MAX(far,sqrt(pow(q.x[i]-cx,2.0)+pow(q.y[i]-cy,2.0)));
                    q.rl=MIN(far,R0);
                    q.rn[0]=na[sm];
                    q.rn[1]=nb[sm];
                    q.rt=tp[sm];
                    q.rz=w;
                    piece.push_back(q);
                };

                for(int k=0; k<nray; ++k)
                if(wa[k]>0.0)
                make_piece(wx[k],wy[k],wa[k]);

                vector<part> S2;
                for(size_t i=0; i<S.size(); ++i)
                if(!dead[i])
                S2.push_back(S[i]);

                // new parts whose union is convex are one part
                bool change=true;
                while(change)
                {
                    change=false;
                    for(size_t i=0; i<add.size() && !change; ++i)
                    for(size_t j=i+1; j<add.size() && !change; ++j)
                    {
                        if(add[i].src!=add[j].src || distance(add[i],add[j].cx,add[j].cy)>add[i].rb+add[j].rb)
                        continue;
                        part q=add[i];
                        q.x.insert(q.x.end(),add[j].x.begin(),add[j].x.end());
                        q.y.insert(q.y.end(),add[j].y.begin(),add[j].y.end());
                        convex_hull(q.x,q.y);
                        measure(q);
                        if(q.a<(add[i].a+add[j].a)*(1.0+1.0e-6))
                        {
                        add[i]=q;
                        add.erase(add.begin()+j);
                        change=true;
                        }
                    }
                }
                S2.insert(S2.end(),add.begin(),add.end());
                S.swap(S2);

                // horns without connection to the rest of the sheet come off
                vector<int> lo;
                for(size_t i=0; i<S.size(); ++i)
                if(distance(S[i],cx,cy)<S[i].rb+2.5*R0)
                lo.push_back(int(i));
                const int nl=int(lo.size());
                vector<int> comp(nl,0),st;
                auto joined = [&](int i, int j)
                {
                    const part &a=S[lo[i]], &b=S[lo[j]];
                    return distance(a,b.cx,b.cy)<a.rb+b.rb && common_edge(a,b)>0.02*h;
                };
                for(int i=0; i<nl; ++i)
                {
                    const part &q=S[lo[i]];
                    double far=0.0;
                    for(size_t k=0; k<q.x.size(); ++k)
                    far=MAX(far,sqrt(pow(q.x[k]-cx,2.0)+pow(q.y[k]-cy,2.0)));
                    if(far>2.5*R0)
                    {
                    comp[i]=1;
                    st.push_back(i);
                    }
                }
                while(!st.empty())
                {
                    const int i=st.back();
                    st.pop_back();
                    for(int j=0; j<nl; ++j)
                    if(comp[j]==0 && joined(i,j))
                    {
                    comp[j]=1;
                    st.push_back(j);
                    }
                }
                vector<char> off(S.size(),0);
                for(int i=0; i<nl; ++i)
                if(comp[i]==0)
                {
                    dvec x,y;
                    double A=0.0;
                    comp[i]=2;
                    st.assign(1,i);
                    while(!st.empty())
                    {
                    const int u=st.back();
                    st.pop_back();
                    const part &q=S[lo[u]];
                    off[lo[u]]=1;
                    if(q.slot>=0)
                    gone.push_back(q.slot);
                    A+=q.a;
                    x.insert(x.end(),q.x.begin(),q.x.end());
                    y.insert(y.end(),q.y.begin(),q.y.end());
                    for(int j=0; j<nl; ++j)
                    if(comp[j]==0 && joined(u,j))
                    {
                    comp[j]=2;
                    st.push_back(j);
                    }
                    }
                    make_piece(x,y,A);
                }
                S2.clear();
                for(size_t i=0; i<S.size(); ++i)
                if(!off[i])
                S2.push_back(S[i]);
                S.swap(S2);

                if(breakout.is_open())
                breakout<<setprecision(9)<<p->simtime+dt<<" "<<src0<<" -1 4 "<<Fv<<" "<<Pf<<" "<<broken<<" "<<piece.size()-np0<<endl;

                if(S.empty())
                break;
                }

                Fbr[0]-=fac*(dx*Fa-dy*Fb)/double(nsb);
                Fbr[1]-=fac*(dy*Fa+dx*Fb)/double(nsb);
                Fbr[2]-=fac*(cx*Fb-cy*Fa)/double(nsb);
                if(fac*Fa>Fbr[3])
                {
                Fbr[3]=fac*Fa;
                Fbr[4]=cx;
                Fbr[5]=cy;
                }
        }
    }

    if(gone.empty() && piece.empty())
    return;

    // back to the list of floes: broken pieces get new entries, parts of the sheet use the freed ones first
    auto to_floe = [&](const part &q, int frozen)
    {
        const fnpf_ice_floe &sr = floe[q.src];
        fnpf_ice_floe fl;
        fl.h = sr.h;
        fl.rho = sr.rho;
        fl.sigf = sr.sigf;
        fl.pw = sr.pw;
        fl.klid = sr.klid;
        fl.clid = sr.clid;
        fl.frozen = frozen;
        fl.upright = 1-frozen;
        fl.seed = sr.seed;
        fl.plate = frozen ? plate : 0;
        fl.from = frozen ? -1 : plate;
        fl.bx.resize(q.x.size());
        fl.by.resize(q.x.size());
        for(size_t n=0; n<q.x.size(); ++n)
        {
        fl.bx[n] = dx*(q.x[n]-q.cx) - dy*(q.y[n]-q.cy);
        fl.by[n] = dy*(q.x[n]-q.cx) + dx*(q.y[n]-q.cy);
        }
        geometry(fl);
        fl.x[0] = hl.x[0] + dx*q.cx - dy*q.cy;
        fl.x[1] = hl.x[1] + dy*q.cx + dx*q.cy;
        fl.x[2] = sr.x[2];
        if(plate>0)
        {
        fl.v[0] = sr.v[0]-sr.w[2]*(fl.x[1]-sr.x[1]);
        fl.v[1] = sr.v[1]+sr.w[2]*(fl.x[0]-sr.x[0]);
        fl.w[2] = sr.w[2];
        }
        if(frozen==0)
        {
        // what is left of a plate can be large: a floe as before, not a piece of the size of the cells
        if(plate>0 && fl.wmin>4.0*dxmean)
        fl.upright = 0;
        if(plate==0 || sqrt(fl.area)<ice_length(fl.h))
        {
        fl.rl = q.rl;
        fl.rb = fl.area/MAX(q.rl,1.0e-10);
        fl.rn[0] = q.rn[0];
        fl.rn[1] = q.rn[1];
        fl.rt = q.rt;
        fl.rz = MIN(q.rz,0.5*q.rl*q.rt/sqrt(q.rn[0]*q.rn[0]+q.rt*q.rt));
        }
        else
        fl.from = -1;
        }
        kinematics(fl);
        return fl;
    };

    vector<fnpf_ice_floe> fro, fre;
    for(const auto &q : S)
    if(q.slot<0)
    fro.push_back(to_floe(q,1));
    for(const auto &q : piece)
    fre.push_back(to_floe(q,0));

    sort(gone.begin(),gone.end());
    gone.erase(unique(gone.begin(),gone.end()),gone.end());
    for(int f : gone)
    {
    floe[f].type = 2;
    sheetfree.push_back(f);
    }
    nfloe -= int(gone.size());

    for(auto &fl : fro)
    put_part(fl);
    for(auto &fl : fre)
    {
    fl.id = int(floe.size());
    floe.push_back(fl);
    }
    nfloe += int(fro.size()+fre.size());
    sheetcut = 1;
}

void fnpf_ice::sheet_sync(lexer *p, ghostcell *pgc)
{
    // the cracks are made on rank 0, the other ranks take over its list of floes
    if(p->mpi_size>1)
    MPI_Bcast(&sheetcut, 1, MPI_INT, 0, pgc->mpi_comm);

    if(sheetcut==0)
    return;
    sheetcut=0;

    if(p->mpi_size>1)
    {
    vector<double> v;
    if(p->mpirank==0)
    {
        v = {double(nfloe),double(nbreak),Arubble,double(floe.size())};
        for(const auto &fl : floe)
        {
        v.insert(v.end(),{double(fl.id),double(fl.type),double(fl.frozen),double(fl.upright),double(fl.seed),double(fl.plate),double(fl.cone),fl.t0,fl.fade,fl.h,fl.rho,fl.sigf,fl.sigmax,fl.pw,
                          fl.klid,fl.clid,fl.Vo,fl.hoe,fl.Th,fl.phih,fl.muh,fl.hd[0],fl.hd[1],double(fl.bx.size())});
        for(int q=0;q<3;++q) v.push_back(fl.x[q]);
        for(int q=0;q<4;++q) v.push_back(fl.q[q]);
        for(int q=0;q<3;++q) v.push_back(fl.v[q]);
        for(int q=0;q<3;++q) v.push_back(fl.w[q]);
        v.insert(v.end(),fl.bx.begin(),fl.bx.end());
        v.insert(v.end(),fl.by.begin(),fl.by.end());
        }
    }
    int n=int(v.size());
    MPI_Bcast(&n, 1, MPI_INT, 0, pgc->mpi_comm);
    v.resize(n);
    MPI_Bcast(v.data(), n, MPI_DOUBLE, 0, pgc->mpi_comm);

    if(p->mpirank>0)
    {
        size_t k=0;
        nfloe = int(v[k++]);
        nbreak = int(v[k++]);
        Arubble = v[k++];
        floe.resize(size_t(v[k++]));
        for(auto &fl : floe)
        {
        fl.id=int(v[k++]); fl.type=int(v[k++]); fl.frozen=int(v[k++]); fl.upright=int(v[k++]); fl.seed=int(v[k++]);
        fl.plate=int(v[k++]); fl.cone=int(v[k++]);
        fl.t0=v[k++]; fl.fade=v[k++]; fl.h=v[k++]; fl.rho=v[k++]; fl.sigf=v[k++]; fl.sigmax=v[k++]; fl.pw=v[k++];
        fl.klid=v[k++]; fl.clid=v[k++]; fl.Vo=v[k++]; fl.hoe=v[k++]; fl.Th=v[k++]; fl.phih=v[k++]; fl.muh=v[k++];
        fl.hd[0]=v[k++]; fl.hd[1]=v[k++];
        const int nv=int(v[k++]);
        for(int q=0;q<3;++q) fl.x[q]=v[k++];
        for(int q=0;q<4;++q) fl.q[q]=v[k++];
        for(int q=0;q<3;++q) fl.v[q]=v[k++];
        for(int q=0;q<3;++q) fl.w[q]=v[k++];
        fl.bx.assign(v.begin()+k,v.begin()+k+nv); k+=nv;
        fl.by.assign(v.begin()+k,v.begin()+k+nv); k+=nv;
        geometry(fl);
        kinematics(fl);
        }
    }
    }

    Yn.resize(floe.size());
    D1.resize(floe.size());
    D2.resize(floe.size());
    D3.resize(floe.size());
}

void fnpf_ice::hull_loads(lexer *p)
{
    // Rank 0, at t^n+1 before the planar contact. The overlap of hull and ice is integrated on strips along
    // the heading, exact in that direction.
    const double dt = p->dt;

    for(size_t hn=0; hn<floe.size(); ++hn)
    {
        if(floe[hn].type!=1 || floe[hn].Th<=0.0)
        continue;

        const fnpf_ice_floe hl = floe[hn];
        const double dx=hl.hd[0], dy=hl.hd[1];          // heading, left normal (-dy,dx)
        const double tphi = tan(hl.phih);
        const double speed = sqrt(hl.v[0]*hl.v[0] + hl.v[1]*hl.v[1]);
        const double ahead = hl.v[0]*dx + hl.v[1]*dy;
        const int nv = int(hl.bx.size());

        // waterline in heading coordinates relative to the hull centre: front, rear and front normal per strip
        double smin=1.0e20,smax=-1.0e20;
        vector<double> ha(nv),hb(nv);
        for(int q=0; q<nv; ++q)
        {
        ha[q] =  dx*hl.bx[q] + dy*hl.by[q];
        hb[q] = -dy*hl.bx[q] + dx*hl.by[q];
        smin = MIN(smin,hb[q]);
        smax = MAX(smax,hb[q]);
        }

        const int breaks = (p->A398>0.0 && Emod>0.0 && ahead>0.0);
        double hmin=1.0e20;
        for(const auto &fl : floe)
        if(fl.type==0 && (fl.frozen || breaks))
        hmin = MIN(hmin,fl.h);

        const int ns = hmin<1.0e19 ? MAX(100,MIN(1000,int((smax-smin)/(0.15*hmin)))) : 100;
        const double ds = (smax-smin)/double(ns);
        vector<double> xf(ns,-1.0e20),xr(ns,1.0e20),na(ns,1.0),nb(ns,0.0),tp(ns,tphi);

        for(int s=0; s<ns; ++s)
        {
            int q1;
            range(ha,hb,smin+(s+0.5)*ds,xr[s],xf[s],q1);
            if(q1<0)
            continue;
            const int q2=(q1+1)%nv;
            const double ex=ha[q2]-ha[q1], ey=hb[q2]-hb[q1];
            const double len=sqrt(ex*ex+ey*ey);
            // the side walls next to the shoulder are nearly vertical: slope limited to tan(psi) = 5*tan(phi)
            na[s] = MAX(ey/len,0.2);
            nb[s] = (ex<0.0 ? 1.0 : -1.0)*sqrt(1.0-na[s]*na[s]);
            if(hl.cone)
            tp[s] = tphi*na[s];
        }

        double Fbr[2]={0.0,0.0}, Fsu[2]={0.0,0.0}, Fro[2]={0.0,0.0};    // on the hull: breaking, submersion, turning

        // overlap of a floe with the hull at the water level
        auto touched = [&](fnpf_ice_floe &fl)
        {
            const double cx=fl.x[0]-hl.x[0], cy=fl.x[1]-hl.x[1];
            if(cx*cx+cy*cy > (fl.rbound+hl.rbound)*(fl.rbound+hl.rbound))
            return false;
            vector<double> wx,wy;
            world_polygon(fl,wx,wy);
            const int nw=int(wx.size());
            vector<double> a(nw),b(nw);
            for(int q=0; q<nw; ++q)
            {
            const double rx=wx[q]-hl.x[0], ry=wy[q]-hl.x[1];
            a[q] =  dx*rx + dy*ry;
            b[q] = -dy*rx + dx*ry;
            }
            for(int s=0; s<ns; ++s)
            {
            double a0,a1;
            int q1;
            range(a,b,smin+(s+0.5)*ds,a0,a1,q1);
            if(q1>=0 && a0<xf[s] && a1>xr[s])
            return true;
            }
            return false;
        };

        // large loose floes break like level ice from the first contact on
        if(breaks)
        for(auto &fl : floe)
        if(fl.type==0 && fl.frozen==0 && fl.rl<=0.0 && fl.rz>=0.0 && sqrt(fl.area)>2.0*ice_length(fl.h))
        if(touched(fl))
        plate_make(fl);

        int sheets=0;
        for(const auto &fl : floe)
        sheets += (fl.type==0 && fl.frozen && fl.plate==0);

        if(sheets>0 && ahead>0.0)
        {
        double Q[6]={0.0};
        sheet_fracture(p,hl,0,speed,smin,ds,xf,xr,na,nb,tp,Q);
        Fbr[0]+=Q[0];
        Fbr[1]+=Q[1];
        }

        map<int,ice_plate> pl;
        if(breaks)
        plates(pl);
        for(auto &kv : pl)
        {
            const ice_plate P = kv.second;
            const double urel = dx*(hl.v[0]-P.u) + dy*(hl.v[1]-P.v);
            double rmax=0.0;
            for(int f : P.part)
            rmax = MAX(rmax, floe[f].rbound+sqrt(pow(floe[f].x[0]-P.x,2.0)+pow(floe[f].x[1]-P.y,2.0)));
            if(urel<=0.0 || pow(P.x-hl.x[0],2.0)+pow(P.y-hl.x[1],2.0) > pow(rmax+hl.rbound,2.0))
            continue;

            const int nb0=nbreak;
            double Q[6]={0.0};
            sheet_fracture(p,hl,kv.first,urel,smin,ds,xf,xr,na,nb,tp,Q);
            if(Q[3]<=0.0)
            continue;

            // reaction on the plate: at most to the speed of the hull
            const double Mz = Q[2] - ((P.x-hl.x[0])*Q[1]-(P.y-hl.x[1])*Q[0]);
            const double ba = -dy*(hl.x[0]+dx*Q[4]-dy*Q[5]-P.x) + dx*(hl.x[1]+dy*Q[4]+dx*Q[5]-P.y);
            const double Fa = dx*Q[0]+dy*Q[1];
            const double dua = dt*(fabs(Fa)/P.m + fabs(Mz*ba)/P.I);
            const double lim = dua>urel ? urel/dua : 1.0;
            Fbr[0]+=lim*Q[0];
            Fbr[1]+=lim*Q[1];

            map<int,ice_plate> pn;
            plates(pn);
            auto it=pn.find(kv.first);
            if(it!=pn.end())
            {
            const ice_plate &N = it->second;
            plate_move(N,N.u-lim*dt*Q[0]/P.m,N.v-lim*dt*Q[1]/P.m,N.w-lim*dt*Mz/P.I,dt);
            }

            // split along the heading through the contact point, if that load is reached
            fnpf_ice_floe at=hl;
            at.x[0] = hl.x[0]+dx*Q[4]-dy*Q[5];
            at.x[1] = hl.x[1]+dy*Q[4]+dx*Q[5];
            const int nb1=nbreak;
            plate_split(p,at,kv.first,lim*Q[3]);
            if(nbreak>nb1)
            plate_connect(plate_new()-1);
            if(nbreak>nb0)
            plate_connect(kv.first);
        }

        // free ice
        for(size_t f=0; f<floe.size(); ++f)
        {
            fnpf_ice_floe &fl = floe[f];
            if(fl.type!=0 || fl.frozen)
            continue;

            // piece that is being turned
            if(fl.rl>0.0)
            {
            const double uh = fl.from<0 ? MAX(0.0, dx*(hl.v[0]-fl.v[0]) + dy*(hl.v[1]-fl.v[1])) : ahead;
            const double z1 = fl.rl*fl.rt/sqrt(fl.rn[0]*fl.rn[0]+fl.rt*fl.rt);
            fl.rz += dt*uh*fl.rt;
            if(fl.rz>=z1)
            {
            fl.rl = 0.0;
            fl.rz = -1.0;
            }
            else
            {
            const double av = MIN(1.0, uh/sqrt(g*fl.h)/(0.8/sqrt(g*1.0)));
            const double th = asin(fl.rz/fl.rl);
            double Mm=0.0,xm=0.0;
            const double Fv = fl.rb*(turning_force(th,fl.rl,fl.h,av,fl.rho,rhow,g,&Mm,&xm) - turning_force(th,fl.rl,fl.h,0.0,fl.rho,rhow,g));
            const double sl = sqrt(fl.rn[0]*fl.rn[0]+fl.rt*fl.rt);
            const double cpsi=fl.rn[0]/sl, spsi=fl.rt/sl;
            const double n1=fl.rn[0]*spsi, n2=fl.rn[1]*spsi, n3=-cpsi;
            const double un=n1, ta=1.0-un*n1, tb=-un*n2, tz=-un*n3;
            const double tl=MAX(sqrt(ta*ta+tb*tb+tz*tz),1.0e-10);
            const double Mi=fl.rb*(fl.rho*fl.h*fl.rl + PI/8.0*rhow*fl.rl*fl.rl);
            const double N=Fv/MAX(cpsi-hl.muh*tz/tl,0.05) + Mi*uh*uh*n1*fl.rt/z1;
            double Fa=N*(n1+hl.muh*ta/tl), Fb=N*(n2+hl.muh*tb/tl);
            // a loose floe takes the reaction itself, at most to the speed of the hull; else the ice behind it
            if(fl.from<0)
            {
            const double lim=MIN(1.0,fl.mass*uh/MAX(dt*Fa,1.0e-20));
            Fa*=lim;
            Fb*=lim;
            const double du=dt*(dx*Fa-dy*Fb)/fl.mass, dv=dt*(dy*Fa+dx*Fb)/fl.mass;
            fl.v[0]+=du;
            fl.v[1]+=dv;
            fl.x[0]+=dt*du;
            fl.x[1]+=dt*dv;
            }
            else if(fl.from>0)
            {
            map<int,ice_plate> pn;
            plates(pn);
            auto it=pn.find(fl.from);
            if(it!=pn.end())
            {
            const ice_plate &P=it->second;
            const double rx=fl.x[0]-P.x, ry=fl.x[1]-P.y;
            const double fx=dx*Fa-dy*Fb, fy=dy*Fa+dx*Fb, mz=rx*fy-ry*fx;
            const double dua=dt*(sqrt(fx*fx+fy*fy)/P.m + fabs(mz)*sqrt(rx*rx+ry*ry)/P.I);
            const double lim=dua>uh ? uh/dua : 1.0;
            plate_move(P,P.u+lim*dt*fx/P.m,P.v+lim*dt*fy/P.m,P.w+lim*dt*mz/P.I,dt);
            }
            }
            Fro[0]-=dx*Fa-dy*Fb;
            Fro[1]-=dy*Fa+dx*Fb;

            // secondary breaking: across the heading, xm ahead of the end at the hull
            if(6.0*Mm>fl.sigf*fl.h*fl.h && xm>fl.h)
            {
            vector<double> wx,wy;
            world_polygon(fl,wx,wy);
            double amin=1.0e20,amax=-1.0e20;
            for(size_t q=0; q<wx.size(); ++q)
            {
            const double a = dx*(wx[q]-fl.x[0]) + dy*(wy[q]-fl.x[1]);
            amin=MIN(amin,a);
            amax=MAX(amax,a);
            }
            const double yw = atan2(2.0*(fl.q[0]*fl.q[3]+fl.q[1]*fl.q[2]),1.0-2.0*(fl.q[2]*fl.q[2]+fl.q[3]*fl.q[3]));
            const double sc = amin + xm/fl.rl*(amax-amin);
            const double l0=fl.rl, sg0=6.0*Mm/(fl.h*fl.h), sf0=fl.sigf;
            const int id=fl.id;
            double Aa=0.0,Ab=0.0;
            fl.rl = xm;
            const int nid = split_floe(p,f,dx*cos(yw)+dy*sin(yw),-dx*sin(yw)+dy*cos(yw),sc,0,Aa,Ab);
            if(nid>=0)
            {
            // split_floe: the entry f is the part ahead, the new one the part at the hull
            fnpf_ice_floe &fa=floe[f];
            fnpf_ice_floe &fb=floe[nid];
            fb.rb = fb.area/fb.rl;
            fa.rl = fa.rz = 0.0;
            fa.from = -1;
            ++nbreak;
            sheetcut = 1;
            if(breakout.is_open())
            breakout<<setprecision(9)<<p->simtime+dt<<" "<<id<<" "<<nid<<" 7 "<<sg0<<" "<<sf0<<" "<<Aa<<" "<<Ab<<endl;
            }
            else
            fl.rl = l0;
            continue;
            }
            }
            }

            const double cx=fl.x[0]-hl.x[0], cy=fl.x[1]-hl.x[1];
            if(cx*cx+cy*cy > (fl.rbound+hl.rbound)*(fl.rbound+hl.rbound))
            continue;

            vector<double> wx,wy;
            world_polygon(fl,wx,wy);
            const int nw=int(wx.size());
            vector<double> a(nw),b(nw);
            double bmin=1.0e20,bmax=-1.0e20;
            for(int q=0; q<nw; ++q)
            {
            const double rx=wx[q]-hl.x[0], ry=wy[q]-hl.x[1];
            a[q] =  dx*rx + dy*ry;
            b[q] = -dy*rx + dx*ry;
            bmin=MIN(bmin,b[q]);
            bmax=MAX(bmax,b[q]);
            }

            // relative velocity of the hull, heading coordinates
            const double ux=hl.v[0]-fl.v[0], uy=hl.v[1]-fl.v[1];
            const double ua=dx*ux+dy*uy, ub=-dy*ux+dx*uy;

            // forces on the ice: normal Fn, friction Ff, heading coordinates
            double Pb=0.0,Pbb=0.0;                      // load on the bow
            double Fna=0.0,Fnb=0.0,Fnz=0.0,Ffa=0.0,Ffb=0.0,Ffz=0.0,Mz=0.0,Mzf=0.0,Fft=0.0,slip=0.0;
            const double fa=dx*cx+dy*cy, fb=-dy*cx+dx*cy;

            auto load = [&](double N, double n1, double n2, double n3, double pa, double pb)
            {
                // friction on the ice along the sliding velocity of the hull in the hull surface
                const double un = ua*n1 + ub*n2;
                const double ta=ua-un*n1, tb=ub-un*n2, tz=-un*n3;
                const double tl=sqrt(ta*ta+tb*tb+tz*tz);
                const double fr = tl>1.0e-10 ? hl.muh*N/tl : 0.0;
                Fna+=N*n1; Fnb+=N*n2; Fnz+=N*n3;
                Ffa+=fr*ta; Ffb+=fr*tb; Ffz+=fr*tz;
                Fft  += fr*tl;
                slip += fr*tl*tl;
                Mz  += (pa-fa)*N*n2 - (pb-fb)*N*n1;
                Mzf += (pa-fa)*fr*tb - (pb-fb)*fr*ta;
            };

            const int s0=MAX(0,int((bmin-smin)/ds-0.5)), s1=MIN(ns-1,int((bmax-smin)/ds+0.5));
            for(int s=s0; s<=s1; ++s)
            {
                const double sb=smin+(s+0.5)*ds;
                double a0,a1;
                int q1;
                range(a,b,sb,a0,a1,q1);
                if(q1<0)
                continue;
                const double o1=MAX(a0,xr[s]), o2=MIN(a1,xf[s]);
                if(o2<=o1)
                continue;
                const double xi1=xf[s]-o2, xi2=xf[s]-o1;
                const double sl=sqrt(na[s]*na[s]+tp[s]*tp[s]);
                const double cpsi=na[s]/sl, spsi=tp[s]/sl;
                const double xiT=hl.Th/tp[s];           // length of the sloping bow along the heading

                    const double q0=(rhow-fl.rho)*g*fl.h;
                    const double e1=MIN(xi2,xiT), e2=MAX(xi1,xiT);
                    if(e1>xi1)
                    {
                    load(q0*(e1-xi1)*ds/cpsi,na[s]*spsi,nb[s]*spsi,-cpsi,xf[s]-0.5*(e1+xi1),sb);
                    Pb  += q0*(e1-xi1)*ds;
                    Pbb += q0*(e1-xi1)*ds*sb;
                    }
                    if(xi2>e2)
                    load(q0*(xi2-e2)*ds,0.0,0.0,-1.0,xf[s]-0.5*(xi2+e2),sb);
            }

            // friction at most stops the sliding of the piece along the hull within the step
            const double lim = Fft>0.0 ? MIN(1.0, fl.mass*slip/(dt*Fft*Fft)) : 0.0;
            const double Ga=Fna+lim*Ffa, Gb=Fnb+lim*Ffb;
            const double Gx=dx*Ga-dy*Gb, Gy=dy*Ga+dx*Gb;

            Fsu[0]-=Gx;
            Fsu[1]-=Gy;

            const double dvx=dt*Gx/fl.mass, dvy=dt*Gy/fl.mass;
            fl.v[0]+=dvx;
            fl.v[1]+=dvy;
            fl.x[0]+=dt*dvx;
            fl.x[1]+=dt*dvy;
            if(fl.upright==0)                           // small pieces: applied at the centre
            fl.w[2]+=dt*(Mz+lim*Mzf)/fl.Ib[2][2];

            // loose floe under the bow for the first time: turned or cracked in two
            if(breaks && Pb>0.0 && fl.rl<=0.0 && fl.rz>=0.0)
            {
            const double l = ice_length(fl.h);
            const double bc = Pbb/Pb;
            const double Pc = 0.25*(rhow-fl.rho)*g*fl.h*fl.area;

            // a few cells wide or less: level from now on like the pieces of the sheet, also what breaks off it
            if(fl.upright==0 && fl.wmin<4.0*dxmean)
            {
            double roll,pitch,yaw;
            quat_to_euler(fl.q,roll,pitch,yaw);
            fl.q[0] = cos(0.5*yaw);
            fl.q[1] = fl.q[2] = 0.0;
            fl.q[3] = sin(0.5*yaw);
            fl.w[0] = fl.w[1] = 0.0;
            fl.upright = 1;
            sheetcut = 1;
            kinematics(fl);
            }

            if(sqrt(fl.area)<=l)
            {
            const int sm = MIN(ns-1,MAX(0,int((bc-smin)/ds)));
            double amin=1.0e20,amax=-1.0e20;
            for(int q=0; q<nw; ++q)
            {
            amin=MIN(amin,a[q]);
            amax=MAX(amax,a[q]);
            }
            fl.rl = amax-amin;
            fl.rb = fl.area/fl.rl;
            fl.rz = 0.0;
            fl.rn[0] = na[sm];
            fl.rn[1] = nb[sm];
            fl.rt = tp[sm];
            fl.from = -1;
            }
            else if(Pb>=Pc)
            {
            // through the contact, through the centre if that leaves a sliver
            const double yw = atan2(2.0*(fl.q[0]*fl.q[3]+fl.q[1]*fl.q[2]),1.0-2.0*(fl.q[2]*fl.q[2]+fl.q[3]*fl.q[3]));
            const double nbx = -dy*cos(yw)+dx*sin(yw), nby = dy*sin(yw)+dx*cos(yw);
            const double s1 = MAX(0.0,0.4*fl.wmin);
            const double sc = MAX(-s1,MIN(s1,bc-(-dy*(fl.x[0]-hl.x[0])+dx*(fl.x[1]-hl.x[1]))));
            const int id = fl.id;
            double Aa=0.0,Ab=0.0;
            const int nid = split_floe(p,f,nbx,nby,sc,0,Aa,Ab);
            if(nid>=0)
            {
            ++nbreak;
            sheetcut = 1;
            if(breakout.is_open())
            breakout<<setprecision(9)<<p->simtime+dt<<" "<<id<<" "<<nid<<" 5 "<<Pb<<" "<<Pc<<" "<<Aa<<" "<<Ab<<endl;
            }
            else
            fl.rz = -1.0;
            }
            }
        }

        floe[hn].Fc[0] = Fbr[0]+Fsu[0]+Fro[0];
        floe[hn].Fc[1] = Fbr[1]+Fsu[1]+Fro[1];
        floe[hn].Frot[0] = Fro[0];
        floe[hn].Frot[1] = Fro[1];
        floe[hn].Fsub[0] = Fsu[0];
        floe[hn].Fsub[1] = Fsu[1];
    }
}
