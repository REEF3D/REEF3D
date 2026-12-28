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

#ifndef FNPF_ICE_H_
#define FNPF_ICE_H_

#include"increment.h"
#include"slice4.h"
#include"fnpf_ice_floe.h"
#include<vector>
#include<array>
#include<fstream>
#include<mpi.h>
#include<map>
#include<random>
#include<string>

class lexer;
class fdm_fnpf;
class ghostcell;
class slice;
class ice_contact;
class lagoon_particles;
class ice_waves;
class seastate_f;

using namespace std;

// Rigid ice floes, compliant-lid coupling (A 380): the floe core of all hydrodynamic models and its FNPF
// coupling. NHFLOW (nhflow_ice), SFLOW (sflow_ice), CFD (cfd_ice) and SEASTATE (seastate_ice) derive from
// this class and give it their free surface, its rate of change and the surface velocity at the cells
// (surface_velocity); the floes, the contact, the breaking, the outputs and the checkpoints are the same.
//
// Each floe acts on the free surface through the pressure
//
//   p = phi * max(0, rho_i*g*h + k*(z_s - z_b) + c*(deta/dt - dz_b/dt)),   z_s = wd + eta,
//
// added to the dynamic FSBC as dFi/dt = ... - p/rho_w (same slot as the wind pressure).
// phi is the footprint coverage of the cell, z_b(x,y) the height of the floe bottom plane.
// The coverage is tapered smoothly over +-A389 cells across the floe edge (area preserving): a sharp
// pressure edge makes the free surface a step of the floe draft, which the single-valued sigma-grid
// surface does not tolerate once the floe moves.
// The weight term makes the static draft exact, the unilateral spring-dashpot k = A381*rho_w*g
// enforces rigid-body kinematics up to O(1/A381) and lets floes lift off.
// The same pressure, integrated over the tilted bottom, plus ice-water skin drag gives the
// hydrodynamic force and moment on the floe: heave/roll/pitch from the lid, surge/sway from the
// bottom slope and the drag, yaw from the drag. Radiation damping and added mass come from FNPF.
//
// Step:  prestep   footprint coverage phi from the floe state at t^n
//        RK stages lid_forcing: footprint, z_b, dz_b/dt from the stage floe state, lid pressure with the stage eta
//                  and stage deta/dt (store_etat), stage loads on the floes, and the floe 6DOF state
//                  advanced with the same RK scheme as the free surface (A 310: SSP-RK3 or RK4).
//                  Integrating floes and surface as one explicit system avoids the added-mass type
//                  instability of a staggered coupling with a stiff lid and light floes.
//        poststep  planar non-smooth contact (ice_contact) as a velocity/position correction, output
//
// Overwash (A 414): water above the floe top flows onto the floe over the edges as over a weir,
// q = C_w*sqrt(2g)*dh^1.5 per edge length (A 415), dh = outside level - (top + h_o), and back when the
// water on the top stands higher. h_o = V_o/A is spread over the floe: its weight goes into the lid
// pressure and the draft, its mass into the floe inertia (translation), the inflow brings the
// momentum rho*q*(u_s - u_floe). The volume is taken from and given back to the edge cells.
//
// Lid pressure cap (A 416, default 1): the net load a floe carries is at most its full-submergence
// buoyancy rho_w*g*(h + h_o). Where a crest stands above the floe top, the lid no longer presses the
// surface down: the water passes over the swamped floe within the potential flow.
// Edge form drag (A 417, default off): 1/2 rho_w C_e d |du_n| du_n per edge length on the submerged
// edges, with the surface velocity relative to the floe normal to the edge.
//
// Planar floes (A 381 0, SEASTATE always): no lid spring, the floes ride on the surface at their
// equilibrium draft, with the tilt of the surface under them; surge, sway and yaw follow from the drag, the
// surface slope, the wind and the contact. For long steps and long runs (drift, jams), where the heave of
// a floe on the lid (seconds and less) is not of interest.
//
// Floes are global: every rank sums its own cells, one MPI_Allreduce per stage, every rank advances
// the floes, rank 0 solves the contact and broadcasts the state.

class fnpf_ice : public increment
{
public:
    fnpf_ice(lexer*, fdm_fnpf*, ghostcell*);
    virtual ~fnpf_ice();

    void ini(lexer*, fdm_fnpf*, ghostcell*);
    void prestep(lexer*, fdm_fnpf*, ghostcell*);
    void store_etat(lexer*, fdm_fnpf*, slice&);
    void lid_forcing(lexer*, fdm_fnpf*, slice&, slice&);
    void poststep(lexer*, fdm_fnpf*, ghostcell*);
    void timestep(lexer*, fdm_fnpf*, ghostcell*);

    // checkpoints (P 48, I 45, G 46): the floes are global, rank 0's state is written (driver_ckpt.cpp)
    void ckpt_state(vector<double>&) const;
    bool ckpt_restore(lexer*, const vector<double>&);
    void flush_outputs();

    // ice cover of the cells (sum of the footprint coverages, at most 1), from the footprints of the step:
    // the wind wave growth (A 373 3, 4) acts on the open water only (wind_f_fnpf.cpp)
    slice4& coverage() {return cover;}

    int floes() const {return nfloe;}

    // floes of a host model with SEASTATE in-process (A 750 1): the spectra act on the floes and the floes on the
    // spectra (seastate_ice.h)
    void attach_waves(lexer*, seastate_f*);
    void wave_fields(lexer*);       // concentration and thickness for the wave step
    ice_waves* waves() const {return pwaves;}

protected:
    // the floes for another model: its name (outputs), its RK stages, the datum of eta
    fnpf_ice(lexer*, ghostcell*, const char*, int, double);
    void setup(lexer*, ghostcell*);
    void wind(lexer*, int, double, double, int, double, double, double, double);    // the wind on the floes

    // horizontal velocity of the water at the surface of cell i,j
    virtual void surface_velocity(lexer*, int, int, double&, double&);

    // wind 10 m above the ice of cell i,j; Coriolis parameter [1/s]
    virtual void air_velocity(lexer*, int, int, double &ua, double &va) {ua=Uwx; va=Uwy;}
    virtual double coriolis(int, int) {return 0.0;}

    // depth of the still water at cell i,j for the grounding of planar floes
    virtual double water_depth(lexer*, int, int) {return 1.0e20;}

    void wave_breaking(lexer*);     // flexural failure by the wave spectra (SEASTATE)
    double coverage_exact(lexer*, const fnpf_ice_floe&, int, int, double&, double&) const;

    void ini_floes(lexer*, ghostcell*, slice&, int);
    void prestep_floes(lexer*);
    void stage_floes(lexer*, slice&, slice&);
    void poststep_floes(lexer*, ghostcell*, slice&, int);
    void timestep_floes(lexer*, ghostcell*);
    void surface_plane(lexer*, const double*, fnpf_ice_floe&);

    string mdl;                     // FNPF, NHFLOW, SFLOW, CFD, SEASTATE
    fdm_fnpf *cf = nullptr;         // FNPF
    int lidmode = 0;                // dispersion of the lid modes in the time step limit: 0 full (tanh), 1 hydrostatic,
                                    // 2 one non-hydrostatic layer
    double lamlid = 0.0;            // k tanh(kd) of the fastest surface mode under the lid [1/m]
    double depth0 = -1.0;           // water depth of the lid modes, <= 0: the datum wd (bed at z = 0)
    double pairlim = 1.0;           // time step limit of floe and water on the lid spring, in units of 1/omega
    int owoff = 0;                  // no overwash in this model or scheme
    ice_waves *pwaves = nullptr;    // the spectra of SEASTATE
    int wavestep = 0;
    int planar;                     // floes ride on the surface (A 381 0)
    slice4 *tauwx = nullptr;        // drag of the floes on the water per area of the cell [Pa], where the
    slice4 *tauwy = nullptr;        // model carries it (not FNPF)

    // input and geometry
    void read(lexer*, ghostcell*);
    void read_file(lexer*);
    void add_polygon(lexer*, vector<double>&, vector<double>&, double, int);
    void floe_field(lexer*, double, double, double, double, double, double, double, double, int, int, int);
    void geometry(fnpf_ice_floe&);
    void place(lexer*, fnpf_ice_floe&, double, double, double, double, double, double);
    void serialize_geometry(vector<double>&);
    void deserialize_geometry(lexer*, vector<double>&);

    // footprint and lid
    void kinematics(fnpf_ice_floe&);
    void footprint(lexer*);
    double zbottom(const fnpf_ice_floe&, double, double) const;
    double zbottom_t(const fnpf_ice_floe&, double, double, double) const;
    double coverage(lexer*, const fnpf_ice_floe&, int, int) const;
    double edge_distance(const fnpf_ice_floe&, double, double) const;
    double ramp(double, double) const;
    void stage_forces(lexer*, slice&, slice&);

    // dynamics
    void derivative(const fnpf_ice_floe&, double*) const;
    void rk_stage(lexer*);
    void ride(fnpf_ice_floe&);
    void ground(lexer*, const fnpf_ice_floe&, double*) const;
    void position_step(lexer*, double, double);     // x <- a x^n + b (x + dt v) and the orientation
    void velocity_step(lexer*, double, double);     // v <- a v^n + b (v + dt F/m) and the angular velocity
    void contact(lexer*);

    // ship hull and level ice
    void hull_loads(lexer*);
    double hull_speed() const;
    void sheet(lexer*, double, double, double, double, double, double, int);
    double ice_length(double) const;
    void sheet_fracture(lexer*, const fnpf_ice_floe&, int, double, double, double, const vector<double>&, const vector<double>&,
                        const vector<double>&, const vector<double>&, const vector<double>&, double*);
    struct ice_plate                // large loose floe of rigidly joined parts, level, free in the plane
    {
        double m=0.0, I=0.0;        // mass, yaw inertia about the centre of mass
        double x=0.0, y=0.0;
        double u=0.0, v=0.0, w=0.0;
        double area=0.0;
        vector<int> part;           // floes
    };
    void plates(map<int,ice_plate>&) const;
    void plate_move(const ice_plate&, double, double, double, double);
    void plate_free(lexer*, map<int,ice_plate>&);
    void plate_make(fnpf_ice_floe&);
    void plate_split(lexer*, const fnpf_ice_floe&, int, double);
    void plate_connect(int);
    int plate_new() const;
    void put_part(fnpf_ice_floe&);
    void sheet_sync(lexer*, ghostcell*);
    int sheetcut = 0;               // rank 0: the sheet was cut in this step
    vector<int> sheetfree;          // rank 0: unused entries of the list of floes, for parts of the sheet
    void broadcast_state(lexer*, ghostcell*);
    static void get_state(const fnpf_ice_floe&, double*);
    static void set_state(fnpf_ice_floe&, const double*);

    // breaking (A 390)
    struct split
    {
        int f;              // floe index at the decision (the cut goes to f or a piece split off f in the same check)
        int mech;           // 1 flexural, 2 contact splitting, 3 spalling (chip on the side n.x >= s)
        double nx,ny,s;     // cut line, world horizontal: n.x = s
        double val;         // stress [Pa], contact force [N] or crushed depth [m]
        double lim;         // strength, splitting load or spall length
    };
    void breaking_moments(lexer*);
    void breaking_decide(lexer*);
    void contact_average(lexer*);
    struct cavg
    {
        double F = 0.0;             // time-averaged pair normal force (A 396)
        double px = 0.0, py = 0.0;  // last contact point
        double nx = 0.0, ny = 0.0;  // last normal, from a to b
    };
    map<pair<int,int>,cavg> cforce;     // key: floe ids (a, b), b < 0: wall
    double tcon;
    void breaking_apply(lexer*, ghostcell*);
    int split_floe(lexer*, size_t, double, double, double, int, double&, double&);
    int cut_valid(fnpf_ice_floe&, const split&, double&, double&, double&, int&);
    double piece_width(const vector<double>&, const vector<double>&) const;
    void world_polygon(fnpf_ice_floe&, vector<double>&, vector<double>&);
    static void clip_halfplane(const vector<double>&, const vector<double>&, double, double, double, double, vector<double>&, vector<double>&);
    static double chord(const vector<double>&, const vector<double>&, double, double, double);
    int breakflag,ndir,noff;
    double sigf,KIC,Csplit,Dmin;
    int ncrack,nradial;             // flexural cracks per floe and check (A 400), radial splitting cracks (A 401)
    double Lspall,Cspall,trub;      // spall length (A 402, <0: h), locality factor, rubble fade-out time
    double Arubble;                 // planform area of the spalled chips cleared as rubble
    double Emod,nu;                 // plate stiffness for the flexural stress (A 397), Emod <= 0: rigid statics
    double wm,wA;                   // Weibull modulus and reference area (A 399)
    mt19937 rng;
    void strength(fnpf_ice_floe&);
    static int beam(int, double, const double*, const double*, const double*, double*);
    vector<double> Mcut;
    vector<int> cmap;       // contact body index -> floe index, last contact solve
    vector<split> splits;
    ofstream breakout;
    ofstream crushout;      // crushing contacts (A 398 > 0), rank 0
    int nbreak;

    // output
    void print_ini(lexer*);
    void print(lexer*);
    void print_vtp(lexer*, int);
    void print_log(lexer*);

    // helpers
    static void quat_to_matrix(const double*, double (*)[3]);
    static void quat_to_euler(const double*, double&, double&, double&);
    static void quat_normalize(double*);
    static void convex_hull(vector<double>&, vector<double>&);

    vector<fnpf_ice_floe> floe;
    int nfloe,nobst;

    // footprint cells, rebuilt every RK stage from the stage floe state
    struct lidcell
    {
        int i,j,f;
        double phi,area,xc,yc;
        double off;     // bottom offset in the taper and in shared cells: draft_f - sum_g phi_g*draft_g
        double ks;      // share of the lid stiffness where ice lies in layers
        double pl;      // lid pressure of the current RK stage
        double pl1;     // lid pressure of the first RK stage, i.e. at the accepted state t^n (bending moments)
    };
    vector<lidcell> cell;
    vector<lidcell> cell1;  // footprint of the first RK stage (accepted state t^n), for the bending moments

    slice4 etat,dtot,cover;

    // overwash (A 414): water on the floe tops as a bulk volume per floe, weir flow over the edges
    int owflag;
    double Cw;
    
    double pcap;    // lid pressure cap in units of the full-submergence buoyancy (A 416)
    double Ce;      // form drag coefficient of the submerged edges (A 417)
    slice4 owr;     // RK-weighted rate of the surface height taken from (>0) or given back to the cells
    double draft_eff(const fnpf_ice_floe&) const;
    double rkweight() const;

    // wind drag on the floes (A 371, A 413)
    double Cai,rhoa,Uwx,Uwy;
    int windarea;
    double wxs,wxe,wys,wye;
    ice_contact *pcontact;
    MPI_Comm comm;
    ghostcell *pgc_;

    // RK state of the floes: x[3], q[4], v[3], w[3]
    static constexpr int NY = 13;
    vector<array<double,NY>> Yn,D1,D2,D3;
    int stage,nstage,stagewarn;

    double rhow,g,wd;
    double alpha,zeta,Cd;
    int nsub;
    double taper,dxmean;
    int is2D;
    double dtfac;       // old time step factor 1/sqrt(1+alpha) (A 403 < 0)
    double dtlid;       // lid stability limit A 403/omega_lid, omega_lid the fastest surface mode under the lid

    // output
    double printtime;
    int printcount;
    ofstream logout,obstout;
    lagoon_particles *lagwriter;    // P 18: the floes in the LAGOON store (rank 0)
};

#endif
