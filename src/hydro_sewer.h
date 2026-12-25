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
#include<string>
#include<vector>

/*--------------------------------------------------------------------
REEF3D::HYDRO sewer: one-dimensional flow in a network of pipes, open
channels and manholes, free surface and pressurised, wet and dry. No lexer
or MPI dependency: the network is small next to a surface grid and runs on
one rank.

Network:  nodes (junctions = manholes, storage basins, outfalls) and links
          (pipes, transverse weirs, orifices), from a SWMM network file
          (read_inp(), hydro_sewer_inp.cpp) or set by hand, then ini()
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
Not in it: trapped air, water hammer (the time step filters it), pumps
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

    enum node_type {JUNCTION,STORAGE,OUTFALL,SURFACE};
    enum stage_type {FREE,NORMAL,FIXED,SERIES};

    struct node
    {
        std::string id;
        node_type type = JUNCTION;
        double x = 0.0, y = 0.0;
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

        double q = 0.0;                         // inflow set from outside [m3/s], < 0 an abstraction (limited to the water)
        double eta = 0.0;                       // head [m]
        double qin = 0.0;                       // inflow of the last step, outfall: the outflow of the network [m3/s]
        double Vspill = 0.0;                    // cumulative [m3]
        double etamax = -1.0e10;
    };

    enum link_type {PIPE,WEIR,ORIFICE,OPENING};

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
        double cd = 0.0, width = 0.0;           // weir: Q = cd width h^1.5 (SI), orifice: discharge coefficient
                                                // OPENING (a gully or a manhole between a SURFACE node a and a junction b), za its
                                                // rim: cd of the orifice, width the length of the rim [m]
        double area = 0.0, cw = 0.0;            // OPENING: open area [m2], weir coefficient
        double lid = 0.0;                       // OPENING: head that lifts the closed lid [m], 0 open. A lifted lid stays off
        bool shut = false;                      // OPENING: the lid is on

        double Q = 0.0, u = 0.0;                // at the middle of a pipe
        double Qmax = 0.0;
    };

    std::vector<node> nodes;
    std::vector<link> links;
    std::vector<series> table;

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
    int unknowns() const {return n;}
    int worst_newton = 0, nested = 0;           // most iterations of a step, solves by the nested iteration
    int halved = 0;                             // steps divided because the iteration did not converge
    long solves = 0;
    bool converged = true;                      // false: a step ended above the tolerance (its error is in error())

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
    };

    void advance(double dt, int level);
    bool substep(double dt, bool last);
    void coefficients(face &f, double dt);
    bool control(face &f, int s, double ed, double ub);
    void coefficients_structure(face &f);
    void coefficients_opening(face &f);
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
