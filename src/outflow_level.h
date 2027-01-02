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

#ifndef OUTFLOW_LEVEL_H_
#define OUTFLOW_LEVEL_H_

#include<cmath>
#include"lexer.h"

//  F 64: the water level at the outflow goes from F 60 to its value (F 62) over the first F 64 seconds of the run, along
//  a cosine, in every solver the same (CFD, NHFLOW, SFLOW and the blocks of a multi-block grid). t: the simulation time,
//  that of the start of the step (p->simtime within a step); I 50: the time at the start of the run. A restart
//  goes on where the run was. F 64 0 or without F 60: the level at once

inline double outflow_level(const lexer *p, double level, double t)
{
    if(!(p->F64>0.0) || p->F60<=-1.0e19)
    return level;

    const double s = (t - p->I50)/p->F64;

    if(s>=1.0)
    return level;

    const double f = s>0.0 ? 0.5*cos(PI + PI*s) + 0.5 : 0.0;

    return f*level + (1.0-f)*p->F60;
}

inline double outflow_level(const lexer *p, double level) { return outflow_level(p,level,p->simtime); }

//  B 77 5: the outflow at the level F 62 that lets the long waves leave. A held level sends them back upstream. The level comes
//  from the Riemann invariants of the depth-averaged flow over the outflow section: u + 2c, which leaves, from the cells at the
//  outflow, u - 2c, which enters, of the given level with the discharge W 10. Where the flow arrives with W 10 the level is the
//  given one, otherwise it departs from it as much as the wave needs to pass. For a constant discharge (B 60 1); SFLOW on one
//  grid (no G 1, G 54) without subgrid bathymetry (A 237). CFD with the level set (F 30): the
//  outflow pressure is that of B 77 3 with this level
inline bool outflow_open(const lexer *p)
{
    if(p->B77!=5 || p->B60!=1 || p->B90>0 || p->F62<=-1.0e19)
    return false;

    if(p->A10==2)
    return p->G1==0 && p->G54==0 && p->A237==0 && (p->F50==2 || p->F50==3);

    if(p->A10==6)
    return (p->F50==2 || p->F50==3) && p->F30>0 && p->F80==0 && p->F81==0;

    return p->A10==5;
}

//  the outflow section: wetted width, width times bed level, area and discharge out of the domain
struct outflow_section
{
    double B=0.0, Az=0.0, A=0.0, Q=0.0;

    void add(double b, double bed, double h, double q) {B += b; Az += b*bed; A += b*h; Q += q;}

    template<class G> void sum(G *pgc)
    {
        B  = pgc->globalsum(B);
        Az = pgc->globalsum(Az);
        A  = pgc->globalsum(A);
        Q  = pgc->globalsum(Q);
    }

    // a section with water, the given level above its mean bed
    bool wet(double level, double hmin) const {return B>1.0e-10 && A>1.0e-10*B && level - Az/B>hmin;}

    double velocity() const {return Q/A;}
    double velocity(const lexer *p, double level) const {return p->W10/(B*(level - Az/B));}

    // the level at the outflow, level: the given one
    double open_level(const lexer *p, double level, double hmin) const
    {
        if(!wet(level,hmin))
        return level;

        const double g = fabs(p->W22);
        const double zb = Az/B;
        const double c = 0.25*(velocity() + 2.0*sqrt(g*A/B) - velocity(p,level) + 2.0*sqrt(g*(level - zb)));

        return c>0.0 ? zb + c*c/g : level;
    }
};

#endif
