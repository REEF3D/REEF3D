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
Architect: Hans Bihs
--------------------------------------------------------------------*/


#ifndef SFLOW_STRUCTURE_LAWS_H_
#define SFLOW_STRUCTURE_LAWS_H_

#include<algorithm>
#include<cmath>

/*--------------------------------------------------------------------
Discharge laws of the hydraulic structures of SFLOW (sflow_structures.h).
No lexer or MPI dependency.

Lines (weir, gate, bridge deck): the discharge per metre width q [m2/s] from the water levels z1, z2 [m] of the two
sides, positive from 1 to 2, q(z1,z2) = -q(z2,z1). Every law grows with z1 and falls with z2, and is zero for equal
levels. The velocity head of the approach flow is not in the levels.

weir    broad crest: free q = c 2/3 sqrt(2/3 g) h1^1.5 (c 1: 1.705 h1^1.5), h1 the head above the crest; drowned from
        h2 = 2/3 h1 on: q = c h2 sqrt(2 g (h1 - h2)); the two and their slopes meet there
gate    opening a above the sill: the jet d = cc a, free q = d sqrt(2 g (h1 - d)), drowned q = d sqrt(2 g (h1 - y)), y the
        depth behind the gate from the momentum balance between the jet and the tailwater (at the limit of drowning, where the
        balance jumps, over two per cent of the tailwater). Where the depth at the gate,
        max(2/3 h1, h2), falls to a the water leaves the leaf: the contraction has gone to 1, the weir law goes on
        Flow over the top of the leaf: weir
deck    bridge under pressure: q = a sqrt(2 g (h1 - max(h2,a/2))/K), a the height under the deck, K from the pier loss at
        the low chord to 1/0.8^2 at a submergence of 0.1 a; flow over the deck: weir

Next to equal levels the square root is replaced by a straight line (the last d0 = min(5 mm, 0.1 h1) of the head): its
slope is infinite, the implicit coupling needs a finite one

culvert discharge Q [m3/s] of the barrels, the smaller of inlet control (weir over the invert, orifice 0.6 A) and outlet
        control (energy: entrance, friction by Manning, exit), box or circular
--------------------------------------------------------------------*/

namespace sflow_law
{
const double g = 9.81;

inline double weir_head(double h1, double h2, double c)     // h1 >= h2, heads above the crest
{
    if(h1<=0.0)
    return 0.0;

    const double d0 = std::min(0.005,0.1*h1);
    const double d = h1 - h2;

    if(d<d0)
    return c*(h1-d0)*std::sqrt(2.0*g*d0)*d/d0;

    if(h2<=2.0/3.0*h1)
    return c*2.0/3.0*std::sqrt(2.0/3.0*g)*h1*std::sqrt(h1);

    return c*h2*std::sqrt(2.0*g*d);
}

inline double weir(double z1, double z2, double crest, double c)
{
    return z1>=z2 ? weir_head(z1-crest,z2-crest,c) : -weir_head(z2-crest,z1-crest,c);
}

inline double gate_jet(double h1, double h2, double a, double cc)      // under the leaf, the depth at the gate above a
{
    // the contraction from the depth at the gate over the opening: 1 where the water just touches the leaf
    const double t = std::max(2.0/3.0*h1,h2)/a;
    const double d = (cc + (1.0-cc)*std::pow(std::max(t,1.0),-7.0))*a;
    double y = d;

    if(h2>d)
    {
    const double m = 2.0*d*(1.0 - d/h2);
    const double r = m*m - 2.0*m*h1 + h2*h2;

        // where the jet drowns (r = 0) the balance jumps from the depth of the jet to m: over the next two per cent of h2 a
        // steep but finite way between them
        if(r>0.0)
        y = d + std::max(m + std::sqrt(r) - d,0.0)*(m>d ? std::min(r/(0.04*h2*h2),1.0) : 1.0);
    }

    return d*std::sqrt(2.0*g*std::max(h1-y,0.0));
}

inline double gate_head(double h1, double h2, double a, double cc, double cw)
{
    if(h1<=0.0 || a<=0.0)
    return 0.0;

    auto q = [&](double h)
    {return std::max(2.0/3.0*h1,h)<=a ? weir_head(h1,h,cw) : cw*gate_jet(h1,h,a,cc);};

    const double d0 = std::min(0.005,0.1*h1);
    const double d = h1-h2;

    return d<d0 ? q(h1-d0)*d/d0 : q(h2);
}

inline double gate(double z1, double z2, double sill, double a, double cc, double cw, double top)
{
    const double q = z1>=z2 ? gate_head(z1-sill,z2-sill,a,cc,cw) : -gate_head(z2-sill,z1-sill,a,cc,cw);
    return q + weir(z1,z2,std::max(top,sill+a),cw);
}

inline double deck_head(double h1, double h2, double a, double K)
{
    if(h1<=0.0 || a<=0.0)
    return 0.0;

    const double sub = std::min(std::max((h1-a)/(0.1*a),0.0),1.0);
    const double Kp = std::max(K,0.02)*(1.0-sub) + 1.5625*sub;
    const double d0 = std::min(0.005,0.1*h1);
    const double d = h1 - std::max(h2,0.5*a);
    const double hf = std::min(a,h1);

    if(d<=0.0)
    return 0.0;

    return hf*(d<d0 ? std::sqrt(2.0*g*d0/Kp)*d/d0 : std::sqrt(2.0*g*d/Kp));
}

inline double deck(double z1, double z2, double bed, double low, double top, double K, double cw)
{
    const double q = z1>=z2 ? deck_head(z1-bed,z2-bed,low-bed,K) : -deck_head(z2-bed,z1-bed,low-bed,K);
    return q + weir(z1,z2,top,cw);
}

// pier loss (Yarnell 1934, round piers K_Y 0.9): the fall of the level in velocity heads, a the share of the width the
// piers take, w = velocity head over depth
inline double piers(double a, double w)
{
    const double KY = 0.9;
    return 2.0*KY*std::max(KY + 10.0*w - 0.6,0.0)*(a + 15.0*a*a*a*a);
}

struct barrel
{
    bool box = false;
    double D = 1.0, B = 1.0;            // height (diameter), width of a box [m]
    double z1 = 0.0, z2 = 0.0, L = 10.0, n = 0.013, ke = 0.5, number = 1.0;
    bool flap = false;                  // no flow from 2 to 1

    double full() const {return box ? B*D : 0.25*M_PI*D*D;}

    void section(double h, double &A, double &R) const
    {
        h = std::min(std::max(h,1.0e-6),D);

        if(box)
        {
        // the crown wets over the last tenth of the height: at once, the discharge jumps where the barrel runs full
        A = B*h;
        R = A/(B + 2.0*h + B*std::max(h/D-0.9,0.0)*10.0);
        return;
        }

        const double t = 2.0*std::acos(std::min(std::max(1.0-2.0*h/D,-1.0),1.0));
        A = D*D/8.0*(t-std::sin(t));
        R = A/(0.5*D*t);
    }

    // critical depth of the discharge Q of one barrel, from the width of the equivalent box
    double critical(double Q) const
    {
        const double b = full()/D;
        return std::min(std::cbrt(Q*Q/(b*b*g)),D);
    }

    double one(double H, double T, double zi, double zo) const   // one barrel, H the level at the inlet, T at the outlet
    {
        const double h1 = H-zi;

        if(h1<=0.0 || H<=T || H<=zo)
        return 0.0;

        // inlet control: a weir, an orifice with the crown under water. Below, the orifice formula (head over the middle of
        // the barrel) falls to zero at half the height; from h1 = D on the smaller one of the two is continuous
        const double b = full()/D;
        double Qi = 0.95*1.705*b*h1*std::sqrt(h1);

        if(h1>D)
        Qi = std::min(Qi,0.6*full()*std::sqrt(2.0*g*(h1-0.5*D)));

        // outlet control: the level at the outlet is the tailwater, or, with the inlet under water, up to half way between
        // the critical depth and the crown. The largest discharge whose losses fit into the head, by bisection
        const double s = std::min(std::max((h1-D)/(0.2*D),0.0),1.0);

        auto fits = [&](double Q)
        {
            const double dc = critical(Q);
            const double zt = std::max(T,zo + dc + 0.5*s*(D-dc));

            if(zt>=H)
            return false;

            double A, R;
            section(0.5*(std::min(h1,D) + std::min(std::max(zt-zo,1.0e-6),D)),A,R);
            return Q*Q*(1.0 + ke + 2.0*g*n*n*L/std::pow(R,4.0/3.0))<=2.0*g*A*A*(H-zt);
        };

        if(fits(Qi))
        return Qi;

        double lo = 0.0, hi = Qi;

        for(int it=0; it<50; ++it)
        {
        const double Q = 0.5*(lo+hi);
        (fits(Q) ? lo : hi) = Q;
        }

        return lo;
    }

    double head(double H, double T, double zi, double zo) const
    {
        // the last 5 mm of the head: a straight line
        const double d0 = 0.005, d = H-T;

        if(d<=0.0)
        return 0.0;

        return d<d0 ? one(H,H-d0,zi,zo)*d/d0 : one(H,T,zi,zo);
    }

    double Q(double e1, double e2) const
    {
        if(e1>=e2)
        return number*head(e1,e2,z1,z2);

        return flap ? 0.0 : -number*head(e2,e1,z2,z1);
    }
};
}

#endif
