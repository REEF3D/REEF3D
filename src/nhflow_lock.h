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

#ifndef NHFLOW_LOCK_H_
#define NHFLOW_LOCK_H_

#include"increment.h"
#include<fstream>
#include<string>
#include<vector>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;

using namespace std;

// Ship locks in NHFLOW: the filling and emptying system of a lock, coupled in both directions with the water of the chamber
// and of the approaches, and the gates. Switched on by a file lock.txt in the case folder (no control key).
//
// 1. The filling system: a network of closed conduits
//      reservoirs   saving basins (level, area), canal reaches (constant level), or a prescribed discharge into a junction
//      junctions    and pressure chambers / longitudinal culverts, cut into n pieces along x (manifold)
//      culverts     between two of them, with a valve; ports (nozzles, side ports, openings in a gate) between a junction and
//                   the water of the NHFLOW grid, for filling and for emptying (or as the intake in the upper approach)
//    Every conduit carries   L/(g A) dQ/dt + (k + k_valve(s)) Q|Q|/(2 g A^2) = H_a - H_b,   k the losses with the velocity of the
//    conduit (outlet loss included), k_valve = (1/(Cc(s) s) - 1)^2 of a lift valve with the opening s (0 ... 1), Cc = 0.62 + 0.38 s^3.
//    Junctions: sum(Q) = 0; reservoirs: A dH/dt = -sum(Q). One backward Euler step per time step, Newton for the heads
//    (Q(H) of a conduit in closed form). At a port H is the head of the NHFLOW water there: free surface + non-hydrostatic
//    pressure. A long wave in the chamber therefore changes the discharge of the ports, and is damped by them.
//
// 2. The water that enters the grid: volume and momentum sources in the cells at the ports
//      water level      d(WL)/dt = -div(q) + sum(S_k)             S_k [m/s] the discharge into the layer k of the column / its area
//      omega            the source of a layer leaves through its faces
//      projection       div(u) = S_k/(D dsigma_k)
//      momentum         + S_k u_jet, u_jet the velocity of the jet at the port (for the outflow: the velocity of the cell)
//                       under a valve in the opening the contracted jet, not faster than sqrt(2 g dH)
//    The discharge is that of the network step, the same in all Runge-Kutta stages: the volume that the reservoirs lose is the
//    volume that the grid gains, to rounding.
//
// 3. Gates: columns whose bed goes up and down (a gate that is lowered into the sill). Closed the columns are dry land (use A 541,
//    the wall next to deep water), open they are the sill. The volume of the gate is exchanged in the gate columns: lowering
//    a gate between equal levels moves no water.
//
//    The water over the crest: the edge of a gate is a step of the bed within one cell. The face there has the depth over the
//    higher side, and each side its own level and velocity over this depth (hydrostatic reconstruction, Audusse et al. 2004):
//    the water below the crest does not flow through the gate and pushes against it. With the mean bed of the two columns and
//    the reconstructed depth-integrated velocities the face carried the whole stream of the deep column onto a crest with
//    a few centimetres of water, which left it at up to 17 m/s, and the water in front of the gate rose by metres.
//    When the opening over the crest is less than half of the open one, the columns within two cells are hydrostatic.
//
// 4. Operation: valve schedules (opening against time), saving-basin sequences (the next valve when the difference of level
//    is down to a residual), and valves that open as fast as the slope of the water surface between two gauges allows.
//
// 5. Volume with a ship: the 6DOF body takes the level in its columns from the water around it (X 15 11, X 13 1), which does not keep
//    the volume exactly (up to 1 % of the filling on coarse grids). With 'closed tau' the difference between the water on the grid
//    (without the hull) and the water that came through the ports is taken out evenly over the chamber, with the time scale tau.
//    Only for a grid without open boundaries.
//
// Explicit NHFLOW (A 510 2, 3) without mesh refinement; not with checkpoints. Keywords: nhflow_lock_read.cpp.

class nhflow_lock final : public increment
{
public:
    nhflow_lock(lexer*, fdm_nhf*, ghostcell*);
    ~nhflow_lock();

    static bool active(lexer*, ghostcell*);             // is there a lock.txt

    void ini(lexer*, fdm_nhf*, ghostcell*);             // the gates, after the ini of the free surface
    void step(lexer*, fdm_nhf*, ghostcell*);            // before the momentum step: valves, network, sources, gates
    void print(lexer*, fdm_nhf*, ghostcell*, bool);     // after the time step

    // hooks in the Runge-Kutta stages
    void mass_source(lexer*, slice&);                   // K of the water level: the ports
    void mass_correction(lexer*, slice&);               // and the correction of a closed chamber
    void omega(lexer*, fdm_nhf*);                       // vertical velocity of the sigma faces
    void projection(lexer*, fdm_nhf*, double);          // right-hand side of the Poisson equation (alpha dt)
    void faces(lexer*, fdm_nhf*, ghostcell*, slice&, double*, double*, double*);   // the face states at a gate under water
    void shallow(lexer*, fdm_nhf*, ghostcell*);         // hydrostatic columns at a gate that is nearly closed
    void momentum(lexer*, fdm_nhf*, int, double*);      // 0 U into F, 1 V into G, 2 W into H
    void dry(lexer*);                                   // the closed gates, wet-dry flags

private:
    struct node                                         // junction or reservoir
    {
        string name; double z=0.0, z0=0.0, area=0.0, x=0.0, out=0.0; bool fixed=false, reservoir=false;
    };
    struct valve
    {
        string name; vector<double> t,s; double open=0.0;
        bool limited=false; double rate=0.0,tstart=0.0,x1=0.0,y1=0.0,x2=0.0,y2=0.0,dhmax=0.0,dh=0.0;   // opened by the gauges
        int seq=-1;
    };
    struct link
    {
        string name; int a=-1,b=-1,v=-1; double A=1.0,L=1.0,k=0.0,Q=0.0,Qn=0.0; int port=-1; bool culvert=false;
    };
    struct opening { double x,y,w; };                   // one nozzle or a strip of an opening: position, share of the discharge
    struct inflow { int node; vector<double> t,q; };    // prescribed discharge into a junction
    struct pcell { int i,j; double w; };
    struct port                                         // the openings that hang on one junction
    {
        string name; int node=-1, link=-1; double A=0.0,x=0.0; double nx=0.0,ny=0.0,nz=1.0;   // area, direction of the jet
        double z0=0.0,z1=0.0;                           // height of the opening, z1<=z0: at the bed (bottom layer)
        int v=-1;                                       // valve in the opening: it opens from below, the jet leaves under it
        double head=0.0; vector<opening> o; vector<pcell> c;    // c: its columns on this rank
    };
    struct sequence
    {
        string name; double tstart=0.0,residual=0.1,tclose=10.0,pause=0.0; vector<int> v; vector<double> topen;
        size_t now=0; int state=0; double t0=0.0,s0=0.0;       // 0 waiting for t0, 1 opening/open, 2 closing, 3 done
    };
    struct gate
    {
        string name; double x0,x1,y0,y1; vector<double> t,z; double crest=0.0,lev=0.0; bool held=false;
        vector<int> ci,cj; vector<double> bed0;
        double sill=0.0;                                // lowest bed of the open gate
    };
    struct gauge { double x,y; };

    void read(lexer*, ghostcell*);
    int find_node(const string&, double) const;
    int find_valve(const string&) const;
    [[noreturn]] void error(const string&) const;
    void add_ports(const string&, const string&, const vector<opening>&, double, double, double, double, double, double,
                   double, double, int);
    void locate(lexer*, ghostcell*);
    double level(lexer*, fdm_nhf*, ghostcell*, double, double);
    static double table(const vector<double>&, const vector<double>&, double);
    void valves(lexer*, fdm_nhf*, ghostcell*);
    void port_heads(lexer*, fdm_nhf*, ghostcell*);
    void solve(double,double);
    void sources(lexer*, fdm_nhf*, ghostcell*);
    void gates(lexer*, fdm_nhf*, ghostcell*, bool);
    static bool inside(lexer*, const gate&, int, int);
    double volume(lexer*, fdm_nhf*, ghostcell*);
    void balance(lexer*, fdm_nhf*, ghostcell*);

    vector<node> N;
    vector<valve> V;
    vector<link> C;
    vector<port> T;
    vector<sequence> S;
    vector<gate> G;
    vector<gauge> M;
    vector<inflow> P;

    double *SQ,*SU,*SV,*SW;     // source of the layer [m/s], times the jet velocity
    double *PX,*PY;             // pressure of the water below the crest of a gate on the gate, faces()
    bool have_ports,have_gates;
    bool volset=false;
    double volw0=0.0;
    int rank;
    double grav,dtout,tout,vol0,volin;
    double levmean;             // mean head of the ports
    double tauv,cv,volcorr;     // closed chamber: relaxation time, rate [m/s] and sum [m3] of the volume correction
    double volgate;             // water exchanged with the gates (this rank)
    ofstream out,outp;
};

#endif
