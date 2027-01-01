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


#ifndef SFLOW_STRUCTURES_H_
#define SFLOW_STRUCTURES_H_

#include"increment.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"sflow_structure_laws.h"
#include<fstream>
#include<string>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;

/*--------------------------------------------------------------------
SFLOW: hydraulic structures in the semi-implicit step (A 238 1, A 210 11/12/13, hydrostatic)

Input: structures.dat in the case folder, world coordinates, levels in the datum of the bed, # comment. One block per
structure, from its keyword and name to "end":

  weir NAME                     an overflow, an embankment, a dam
      line x1 y1 x2 y2 ...      polyline across the flow
      crest z [z2 ...]          one level, or one per point of the line
      coef c                    1: broad crest, 1.705 h^1.5 (default)
      breach x y                the crest fails around the point of the line next to (x,y) ...
      start t | level z         ... from this time [s], or when the water at the point is higher than z
      bottom z                  lowest level of the breach
      prescribed B T            breach width B [m] and bottom reached in T [s] ... or
      erosion B0 T0 uc          width B0 and bottom reached in T0, then widening after Verheij and van der Knaap (2003) with
                                the critical velocity uc [m/s] of the material (sand 0.2, clay 0.5 to 1)
  end
  gate NAME
      line ...
      sill z
      opening a | file.dat      [m], or a file with lines "t a"
      width b                   clear width [m] (default: the length of the line)
      top z                     top of the leaf, water flows over it (default: never)
      contraction c             0.61
      coef c                    of the weir law, 1
      control x y zlow zhigh rate amin amax     the opening grows by rate [m/s] while the water at (x,y) is above zhigh and
                                shrinks while it is below zlow
  end
  bridge NAME
      line ...
      deck zlow ztop            low chord and top of the deck
      piers a                   share of the width taken by piers (0)
      loss K                    pier loss in velocity heads (default: Yarnell 1934, round piers)
  end
  culvert NAME
      from x y z                inlet and its invert
      to x y z                  outlet and its invert
      circular D | box B D      barrels n (1)
      length L                  default: the distance
      manning n                 0.013
      entrance k                0.5
      flap                      no flow back
  end
  pump NAME
      from x y | to x y
      capacity q | file.dat     [m3/s], or a file with lines "t q" (a turbine that stops)
      start z | stop z          levels at the intake
  end

Lines lie on the faces between two cells whose centres are on different sides of the line: the chain of faces has no
hole. Each face counts with the part of its length that is across the line, so that the sum is the length of the line.
The crest is never below the higher bed of the two cells

Coupling. The face of a line is closed for the shallow water step: its discharge q(z1,z2) (sflow_structure_laws.h) enters
the eta system, linearised around the last iterate,
    q = q* + G1 (z1 - z1*) - G2 (z2 - z2*),
the common part min(G1,G2) as the coefficient of the face, the rest on the diagonal of its own cell. The system is solved
again until q agrees with the law at the new levels. No limit on the time step, both cells see the same q: the volume is
exact. Where a law is steep (a gate about to drown) Newton steps can jump between its two sides: from the 5th iterate on
the slopes are at least the secant slope between the iterates. A bridge below its low chord is an open face with the pier
loss as additional friction of the face and of its two cells; above it the law of the deck takes over.
Culverts and pumps connect two places: the discharge is a source in one and a sink in the other, found in the same
iteration with the measured response of the two levels to it (secant). The more goes through, the less the law gives at
the new levels: the iterates on the two sides of the solution are a bracket. From the 4th one on (two levels that are
nearly the same, where the law is a root of their difference; a pump that empties its intake) the next iterate is that of
the secant inside the bracket (Illinois), and a bracket below the tolerance of the discharge is the solution.
Momentum: over a line the water keeps the velocity of the cell it comes from; through culverts and pumps it has none

Output: REEF3D_SFLOW_Log/REEF3D-SFLOW-Structure-<NAME>.dat, every step: time, discharge, the two levels, state
Not with multi-block grids, mesh refinement, curvilinear grids, the non-hydrostatic pressure, sediment
On a device (N 60) the code here runs on the host for the cells next to the structures (sflow_device_struc.cpp)
--------------------------------------------------------------------*/

class sflow_structures : public increment
{
public:
    sflow_structures(lexer*, fdm2D*, ghostcell*);
    static bool on(const lexer*);

    // t^n: the state of gates and breaches, the faces that are closed for the shallow water step
    void begin(lexer*, fdm2D*, ghostcell*, double t);
    void close_faces(lexer*, slice &Hx, slice &Hy);
    void friction(lexer*, fdm2D*, slice &qx, slice &qy, slice &Hx, slice &Hy, slice &alx, slice &aly, slice &alc);
    bool side(int ii, int jj, int s) {return (int(sides(ii,jj)) & (s==1 ? 1 : (s==2 ? 2 : (s==3 ? 4 : 8))))!=0;}

    // one iterate: the structures at the levels eta into the system, then what the solution eta gives
    void add(lexer*, ghostcell*, slice &eta, slice &ax, slice &ay, slice &bdiag, slice &rhs);
    double worst = 0.0;
    bool converged(lexer*, ghostcell*, slice &eta);
    static const int ITMAX = 15;
    int iterations = 0;
    double noise = 0.0;     // of the levels [m] (a device in single precision): a smaller change shows no response

    // culverts and pumps of the step: rank, cell and cell area of the two ends, discharge from 1 to 2 (sflow_transport)
    template<class F> void conduits(F f) const
    {
        for(const structure &s : st)
        if(s.type==CULVERT || s.type==PUMP)
        f(s.r1,s.i1,s.j1,s.A1,s.r2,s.i2,s.j2,s.A2,s.Q);
    }

    // the faces (x 1 or y 2, between (i,j) and the next cell; an open bridge) and the other cells whose levels are read here
    template<class F> void each_face(F f) const
    {
        for(const face &o : fc)
        f(o.dir,o.i,o.j,o.open);
    }

    template<class F> void each_cell(F f) const
    {
        for(size_t n=0; n<st.size(); ++n)
        {
            if(st[n].control && gauge_r[n]==1)
            f(gauge_i[n],gauge_j[n]);

            if((st[n].type==CULVERT || st[n].type==PUMP) && st[n].r1==1)
            f(st[n].i1,st[n].j1);

            if((st[n].type==CULVERT || st[n].type==PUMP) && st[n].r2==1)
            f(st[n].i2,st[n].j2);
        }
    }

    // the step: source of the cells [m/s], discharges of the faces for the advection of the next step
    double source(int ii, int jj) {return src(ii,jj);}
    void sources(lexer*);
    void faces(lexer*, slice &qx, slice &qy) const;
    void log(lexer*, ghostcell*, slice &eta, slice &qx, slice &qy, double t);

    void flush() {for(auto &o : out) o.flush();}

    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(const std::vector<double>&);

private:
    enum kind {WEIR,GATE,BRIDGE,CULVERT,PUMP};

    struct series
    {
        std::vector<double> t, v;
        double at(double) const;
    };

    struct structure
    {
        kind type;
        std::string name;
        std::vector<double> x, y, s;            // line in the coordinates of the grid, arc length
        std::vector<double> crest;
        double coef = 1.0;
        // breach
        bool breach = false, erosion = false, failed = false;
        double bx = 0.0, by = 0.0, bs = 0.0, tstart = -1.0, zstart = 1.0e20, zbot = -1.0e20, B = 0.0, T = 1.0, uc = 0.2;
        double t0 = 0.0, width = 0.0, bottom = 0.0, top0 = 0.0;
        // gate
        double sill = 0.0, a = 0.0, ztop = 1.0e20, cc = 0.61, clear = -1.0;
        series open;                            // opening of a gate, capacity of a pump
        bool control = false;
        double cx = 0.0, cy = 0.0, zl = 0.0, zh = 0.0, rate = 0.0, amin = 0.0, amax = 1.0e20;
        // bridge
        double low = 1.0e20, deck = 1.0e20, pier = 0.0, K = -1.0;
        // culvert, pump
        double x1 = 0.0, y1 = 0.0, x2 = 0.0, y2 = 0.0;
        sflow_law::barrel pipe;
        double low1 = -1.0e20, low2 = -1.0e20;  // bed of the cells
        double cap = 0.0, zon = -1.0e20, zoff = -1.0e20;
        bool running = true;
        // step
        double Q = 0.0, z1 = -1.0e20, z2 = -1.0e20; // discharge [m3/s], levels (none before the first step: a breach
                                                // that waits for a level below the datum)
        double Qs = 0.0, resp = 1.0;            // point structures: iterate, response of the level difference to Q
        double dz0 = 0.0, Q0 = 0.0;             // iterate before, for the secant
        bool have0 = false;
        double qa = 0.0, ra = 0.0, qb = 0.0, rb = 0.0;  // the bracket: r(qa) > 0 > r(qb), r the law minus the iterate
        int ha = 0, hb = 0, side = 0;
        double A1 = 1.0, A2 = 1.0;              // cell areas
        int r1 = 0, r2 = 0;                     // this rank holds the inlet, the outlet
        int i1 = 0, j1 = 0, i2 = 0, j2 = 0;
    };

    struct face
    {
        int n, dir, i, j;                       // structure, 1 x or 2 y, between (i,j) and (i+1,j) or (i,j+1)
        double s, w, len, bed;                  // arc length, share of the face, face length, higher bed
        bool own, open;                         // counted by this rank; an open bridge
        double sg;                              // the sign of the side of the line of cell 1
        double q, G1, G2, e1, e2, qn;           // linearisation (per metre of face), discharge
        double S = 0.0;                         // the largest secant slope of the step (add)
    };

    void read(lexer*, fdm2D*, ghostcell*);
    void stop(lexer*, ghostcell*, const std::string&) const;
    void trace(lexer*, fdm2D*, ghostcell*, int n);
    void cell(lexer*, ghostcell*, double x, double y, int &r, int &ci, int &cj, double &A, const std::string&) const;
    double level(lexer*, ghostcell*, slice &eta, int r, int ci, int cj) const;
    double law(const face&, double z1, double z2) const;
    static bool bracket(structure&, double r);
    double point_law(const structure&, double z1, double z2) const;
    void derivatives(const face&, double z1, double z2, double &q, double &G1, double &G2) const;
    void clear(lexer*, slice&) const;

    std::vector<structure> st;
    std::vector<face> fc;
    std::vector<int> gauge_r, gauge_i, gauge_j;     // control gauge or breach point of a structure
    slice4 src, sides;
    double wd = 0.0, dt = 0.0;
    std::vector<std::ofstream> out;
};

#endif
