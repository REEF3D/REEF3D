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

#ifndef HYDRO_SEWER_H_
#define HYDRO_SEWER_H_

#include"hydro_sewer_lu.h"
#include"hydro_sewer_section.h"
#include<array>
#include<string>
#include<vector>

/*--------------------------------------------------------------------
REEF3D::HYDRO sewer: one-dimensional flow in a network of pipes, open
channels and manholes, free surface and pressurised, wet and dry. No lexer
or MPI dependency: the network is small next to a surface grid and runs on
one rank.

Network:  nodes (junctions = manholes, storage basins, outfalls) and links
          (pipes, transverse weirs, orifices, pumps, outlets with a rating
          curve), from a SWMM network file (read_inp(), hydro_sewer_inp.cpp)
          or set by hand, then ini()
Grid:     staggered. The heads are at the nodes and at points inside every
          pipe (distance <= dx), the velocities at the faces between them.
          The volume of a head point is that of the half segments of the
          pipes that meet there, plus the shaft of a node
Scheme:   semi-implicit (Casulli & Stelling 2013, Int. J. Numer. Meth.
          Fluids 73, 600-614): friction and head gradient implicit, the
          momentum at a face put into the continuity of the head points,
              V(eta) + T eta = b
          V: the exact volume of the sections, no Preissmann slot. Full pipes
          have no storage, the same system then gives their pressure.
          Newton iteration; where it does not converge the nested Newton
          iteration on V = V1 - V2 (hydro_sewer_section::split), a step where
          both fail is divided
          Volumes never get negative and mass is conserved for any time step
Advection upwind, implicit in the velocity of the face, no Courant limit;
          momentum form in the pipes, energy form where a node accelerates the
          flow into a pipe. A junction hands on the flow-weighted velocity of
          its inflows (no angle); a storage basin holds the water at rest
Free fall at the end of a pipe above the water of its node (drop manhole,
          free outfall): a critical section at the end, its discharge from the
          energy head; supercritical flow keeps its depth. A steep pipe takes
          from its node at most the critical discharge of the energy head there
          (inlet control, with velocity_head)
Pumps:    the discharge of their curve at the heads of the start of the step,
          implicit where it depends on the head, never more than the water of
          the node they pump from. Start and stop levels, control rules: read at
          the start of every step (hydro_sewer_rules.cpp)
Not in it: trapped air, water hammer (the time step filters it)
Surface:  gullies and manholes to a two-dimensional surface model (OPENING): the
          smaller of the weir over the rim, Q = 2/3 cw width (2g)^0.5 h^1.5
          (drowned: Villemonte), and the orifice, Q = cd area (2g dh)^0.5, in both
          directions; coefficients: Rubinato et al. (2017), J. Hydrol. 552, 421-432
Overload: a node whose head passes its ground level spills: without a pond
          area the water leaves the network (Vspill), with one it stands on it

theta:    1 (default). A lower value damps free oscillations less, but only for
          pipes that stay full: where a pipe fills it gives false pressure
          peaks (validation: up to 37 m of water). Leave 1 for a storm
Accuracy: Regression/unit/hydro_sewer_test.cpp (theory and EPA SWMM 5.2)
--------------------------------------------------------------------*/

class hydro_sewer
{
public:
    struct series                               // piecewise linear in time, held outside
    {
        std::string id;
        std::vector<double> t, v;
        double at(double tt) const;
    };

    struct pattern                              // factors of the dry weather flow
    {
        std::string id;
        int type = 2;                           // 0 per month, 1 per day (Sunday first), 2 per hour, 3 per hour of Saturday and Sunday
        std::vector<double> f;
    };

    struct dryflow
    {
        double q = 0.0;                         // average [m3/s]
        std::array<int,4> pat = {-1,-1,-1,-1};  // pattern of every type, -1 none
    };

    enum node_type {JUNCTION,STORAGE,OUTFALL,SURFACE};
    enum stage_type {FREE,NORMAL,FIXED,SERIES};

    struct node
    {
        std::string id;
        node_type type = JUNCTION;
        double x = 0.0, y = 0.0;
        bool placed = true;                     // false: without coordinates, in no cell of the grid
        double z = 0.0;                         // invert [m]
        double ground = 1.0e10;                 // level at which it spills [m]
        double A = 1.167;                       // plan area of the shaft, SURFACE: of its cells [m2]
        double pond = 0.0;                      // plan area above the ground, 0: the water above it is lost [m2]
        double h0 = 0.0;                        // initial depth [m]
        std::vector<double> sh, sa;             // storage: depth [m], area [m2]
        stage_type stage = FREE;                // outfall
        double level = 0.0;                     // outfall FIXED [m]
        int tser = -1;                          // outfall SERIES
        bool gate = false;                      // outfall with a flap gate
        double qbase = 0.0, qfac = 1.0;         // inflow qbase + qfac series(t) [m3/s]
        int qser = -1;
        std::vector<dryflow> dry;               // dry weather flows, in addition

        double q = 0.0;                         // inflow set from outside [m3/s], < 0 an abstraction (limited to the water)
        double eta = 0.0;                       // head [m]
        double qin = 0.0;                       // inflow of the last step, outfall: the outflow of the network [m3/s]
        double Vspill = 0.0;                    // cumulative [m3]
        double etamax = -1.0e10;
    };

    enum link_type {PIPE,WEIR,ORIFICE,OPENING,PUMP,OUTLET};
    enum weir_top {OPEN,CAPPED,SUBMERGED};      // a head above the opening of a weir: no upper edge, no more discharge, an orifice
    enum curve_type {ALL,                       // pump: all the water that arrives
                     VOLUME_STEP,DEPTH_STEP,    // pump: by the volume or the depth of node a, in steps
                     LIFT,                      // pump: by the head it lifts against
                     DEPTH,                     // pump: by the depth of node a, outlet: by the depth above za
                     HEAD};                     // outlet: by the head difference, below za by the depth above it

    struct link
    {
        std::string id;
        link_type type = PIPE;
        int a = -1, b = -1;                     // nodes, Q > 0 from a to b
        hydro_sewer_section sec;                // pipe, orifice: its opening
        double L = 0.0, n = 0.013;              // length [m], Manning n
        double za = 0.0, zb = 0.0;              // invert at the ends [m], weir and orifice: za the crest
        double ka = 0.0, kb = 0.0, kavg = 0.0;  // losses K u^2/2g at the entrance, the exit and along the pipe
        bool gate = false;                      // no flow from b to a
        bool distant = false;                   // PIPE: far from what is looked at, segments of up to 50 m
        double cd = 0.0, width = 0.0;           // weir: Q = cd width h^1.5 (SI), orifice: discharge coefficient
                                                // OPENING (a gully or a manhole between a SURFACE node a and a junction b), za its
                                                // rim: cd of the orifice, width the length of the rim [m]
        double area = 0.0, cw = 0.0;            // OPENING: open area [m2], weir coefficient
        double lid = 0.0;                       // OPENING: head that lifts the closed lid [m], 0 open. A lifted lid stays off
        bool shut = false;                      // OPENING: the lid is on
        double plate = 0.0;                     // OPENING: area of the grate, bars and openings [m2], 0 no grate
        double keep = 0.0;                      // OPENING: share of the leaves going down that stays on the grate
        double least = 0.0;                     // OPENING: share of the openings that leaves do not shut (kerb inlet, loose leaves)
        double caught = 0.0;                    // OPENING: leaf area on the grate [m2]
        double passed = 0.0;                    // OPENING: leaf area that went into the pipes [m2]
        double vol = 0.0;                       // volume from a to b in the last step() [m3], net
        weir_top top = OPEN;                    // WEIR, the height of the opening is sec.H

        curve_type law = ALL;                   // PUMP, OUTLET
        std::vector<double> cx, cy;             // their curve: volume, depth or head [m3, m] and discharge [m3/s]. OUTLET without
                                                // one: Q = cd H^cw
        double on = 0.0, off = 0.0;             // PUMP: depth in node a that starts and stops it [m], 0 none
        double setting = 1.0;                   // PUMP: 0 stopped, 1 running, other values its speed; OUTLET: factor of Q;
                                                // ORIFICE: open part of its height
        double rate = 0.0;                      // ORIFICE: time to open or close [s]
        double target = 1.0;                    // the setting it moves to
        double tset = 0.0;                      // time when it was last opened or closed [s]

        double Q = 0.0, u = 0.0;                // at the middle of a pipe
        double Qmax = 0.0;
        double tfull = 0.0;                     // PIPE, closed: time it was full at both ends [s]
        double back = 0.0;                      // OPENING: cumulative volume that came up [m3]
    };

    std::vector<node> nodes;
    std::vector<link> links;
    std::vector<series> table;
    std::vector<pattern> patterns;

    // control rules: conditions joined from the left, AND ends at the first false one
    enum rule_value {NODE_DEPTH,NODE_HEAD,NODE_VOLUME,LINK_FLOW,LINK_SETTING,TIME_OPEN,TIME_CLOSED,TIME,CLOCK};
    enum rule_relation {LT,LE,GT,GE,EQ,NE};

    struct condition
    {
        bool either = false;                    // OR
        rule_value what = NODE_DEPTH;
        int k = -1;                             // node or link
        rule_relation rel = GT;
        double v = 0.0;                         // SI, times in s
    };

    struct action
    {
        int l = -1;
        double setting = 1.0;
    };

    struct rule
    {
        std::string id;
        double priority = 0.0;
        std::vector<condition> when;
        std::vector<action> then, otherwise;
    };

    std::vector<rule> rules;
    int switched = 0;                           // changes of a setting since ini()

    int day0 = 0;                               // day of t = 0, days since 1970-01-01, and its time [s]
    double clock0 = 0.0;

    // parameters
    double dx = 10.0;                           // longest pipe segment [m]
    double dtmax = 5.0;                         // longest time step, step() divides longer ones [s]
    double theta = 1.0;
    double g = 9.81;
    bool velocity_head = true;                  // water that speeds up from a node into a pipe takes the head u^2/2g from the
                                                // node; false: as SWMM, which has it only through its entrance losses

    bool read_inp(const std::string &file, std::string &error, std::vector<std::string> &notes);
    bool ini(std::string &error);
    void set_level(double level);               // water at rest at this level

    // the surface: a SURFACE node stands for cells of a surface grid with plan area A and bed z, open to the pipes
    // through OPENING links and through pipes that end there (outfalls). Its water is part of the implicit system of
    // the step, so that neither the surface nor a manhole can be overdrawn. Before a step the surface model sets
    // the node, after the step it takes the change of the volume
    void set_surface(int node, double A, double z, double volume);
    double surface_volume(int node) const {return V[cell[node]];}

    // state for checkpoints
    void get_state(std::vector<double> &s) const;
    bool set_state(const std::vector<double> &s);

    void step(double dt);

    // state and budget [m3]
    double t = 0.0;
    double volume() const;                      // in the pipes and nodes, without the surface
    double Vsurf = 0.0;                         // from the surface into the network, net
    double Vin = 0.0, Vout = 0.0, Vspill = 0.0, V0 = 0.0;
    double error() const {return volume() - V0 - Vin - Vsurf + Vout + Vspill;}

    double pipe_depth(int l, double s) const;   // depth at s = 0..1 along a pipe
    double full_discharge(int l) const;         // Manning discharge of the full pipe at its bed slope [m3/s], 0 without a slope
    int unknowns() const {return n;}
    int worst_newton = 0, nested = 0;           // most iterations of a step, solves by the nested iteration
    int halved = 0;                             // steps divided because the iteration did not converge
    long solves = 0;
    bool converged = true;                      // false: a step ended above the tolerance (its error is in error())

    // leaves on a grate: they fall on it at random and cover each other, the share least + (1-least) exp(-caught/plate)
    // of the openings stays free; the rim and the open area shrink with it
    static double free_share(const link &lk);
    void catch_leaves(int l, double area);      // leaf area that goes down this opening

    int find_node(const std::string &id) const;
    int find_link(const std::string &id) const;

private:
    struct piece                                // half segments of a pipe at a head point
    {
        int sec;
        double len, z;
    };
    struct face
    {
        int a, b;                               // head points, outfalls: -1 - node
        int l;                                  // link
        double dx, za, zb;                      // bed at the ends
        bool na, nb;                            // the end is a node
        int fa, fb;                             // faces of the same pipe on the sides of a and b
        double k;                               // loss coefficient
        int edge;
        double u, Q;                            // state
        double A;                               // of the step
        double th, c0, ca, cb, qo;              // of the step: Q = c0 + ca eta_a - cb eta_b, explicit discharge
        int way;                                // critical section at a free fall, water only from a to b (1) or from b to a (-1)
        double ub;                              // velocity behind it
        double q0;                              // PUMP, OUTLET: discharge at the old heads, > 0 from a to b
    };

    void advance(double dt, int level);
    bool substep(double dt, bool last);
    void coefficients(face &f, double dt);
    bool control(face &f, int s, double ed, double ub);
    void coefficients_structure(face &f);
    void coefficients_opening(face &f);
    void coefficients_device(face &f);
    double device(const link &lk, double ea, double eb, double &k, double *most = nullptr, double ea1 = 0.0, double eb1 = 0.0) const;
    void node_parts(int k, double e, double &V1, double &W1, double &V2, double &W2) const;
    double node_volume(int k) const;            // without the pipes that end there
    double dry_flow(const node &nd, double tt) const;
    void settings(double dt);                   // pumps and gates for the coming step
    bool holds(const condition &c, double dt) const;
    bool surface(int i) const {return i>=0 && nid[i]>=0 && nodes[nid[i]].type==SURFACE;}
    void volume_parts(int i, double e, double &V1, double &W1, double &V2, double &W2) const;
    double volume_at(int i, double e) const;
    bool newton(bool nest);
    void alone(int i, double b);                // a head point whose head acts on no discharge
    double head(int i) const {return i>=0 ? eta[i] : nodes[-1-i].eta;}

    int n = 0;                                  // unknowns: junctions and storage basins, then the points in the pipes
    std::vector<int> nid, cell;                 // unknown -> node (-1 in a pipe), node -> unknown (-1 outfall)
    std::vector<double> bed, eta, V;
    std::vector<std::vector<piece>> parts;
    std::vector<face> faces;
    std::vector<int> lf0, lf1;                  // first and last face of a link
    std::vector<double> mom, qmom;              // per node: sum Q u and sum Q of its inflows

    hydro_sewer_lu lu;
    std::vector<double> Td, rhs, x, r;          // diagonal of T, b, iterate, residual
    std::vector<char> solo;                     // its head acts on no discharge of this step: not in the system, 2: it gets water
    double dts = 0.0;
};

#endif
