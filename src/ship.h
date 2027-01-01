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

#ifndef SHIP_H_
#define SHIP_H_

#include"6DOF_load.h"
#include"ship_models.h"
#include<vector>
#include<fstream>
#include<string>

class lexer;

using namespace std;

//  Ship module (X 350 1): semi-empirical hull loads, propulsion and steering of a 6DOF hull,
//  read from ship.dat in the case folder. Solver independent: the hull is the 6DOF surface
//  triangulation, the state that of the rigid-body core; the propeller acts on the fluid
//  through the actuator disk of the coupling (NHFLOW, CFD).
//  With a hull that REEF3D::CORAL moves (fluid_body, X 10 1; FNPF, NHFLOW, CFD) the same loads go to CORAL with those of the
//  fluid (sixdof_obj::external_load_models), beside its moorings, thrusters or sails. Friction, cross-flow drag, roll
//  damping, propeller and rudder then belong either here or in coral.txt (hull_calm, roll_damping, dp, foil), not in both.
//
//  ship.dat (one keyword per line, # comments; all optional):
//
//  hull
//   lpp            L            length for the Reynolds number [m]     (default: waterline length)
//   wetted_surface S            [m^2]                                 (default: hull below the still water level)
//   form_factor    k            (1+k) C_F                              (default 0)
//   friction       0|1          ITTC-1957 frictional resistance        (default 1; 0 for CFD and with X 38 1)
//   viscosity      nu           kinematic viscosity [m^2/s]            (default W 2)
//   roll_damping   B44 B44q     linear [N m s] and quadratic [N m s^2]  (default 0 0)
//   crossflow      Cd           cross-flow drag coefficient            (default 0: off)
//   strips         n            strips for the cross-flow drag         (default 40)
//   thrust         T [x z]      constant thrust along the ship x-axis [N] at (x, z) relative
//                               to the CoG in the ship frame           (default 0); the pitch
//                               moment is z T, x lies on the line of action and has no effect
//   current        Ux Uy        uniform current, inertial frame [m/s]: the hull, propeller and
//                               rudder models use the velocity relative to it (ship held in a
//                               current instead of towed)              (default 0 0)
//   current_field  0|1          1 (NHFLOW): the current is the water velocity the solver computes at the
//                               ship, instead of the constant of current: the mean over the draft at 21
//                               points along the hull, their mean and the slope of its cross component
//                               over the length (a straight line, least squares). The hull, propeller and
//                               rudder models use the velocity and the yaw rate relative to that line, the
//                               MMG added masses its rate of change as well. Points outside the domain are
//                               left out. The orbital velocity of waves is in it: for currents without
//                               waves. Needs hull_in_flow 0, set by itself: in the cells of a hull that is
//                               in the flow the velocity is that of the hull                (default 0)
//   hull_in_flow   0|1          0 (NHFLOW, direct forcing X 15 0-7): the hull does not act on the water, the
//                               water moves as without the ship; with propeller_source 0 (set by itself).
//                               For manoeuvring with the MMG model (mmg_fluid 0) in surge, sway and yaw on
//                               a coarse grid; the loads of the solver on the hull are the pressure of the
//                               undisturbed water                                          (default 1)
//   approach       U tr tf      approach phase: the speed relative to the water follows a smooth
//                               ramp 0 -> U over tr [s] and is held until tf [s] by a controller
//                               (surge with feed-forward, sway and yaw held at 0); the rudder
//                               stays at 0 until tf. Start from rest instead of an initial
//                               velocity (X 102): no impulsive start of the flow (default off)
//
//  propeller (body force, Hough-Ordway actuator disk)
//   propeller      x y z D      disk centre relative to the CoG [m], diameter [m]
//   propeller_hub  rh           hub radius / tip radius                (default 0.2)
//   propeller_kt   kt0 kt1 kt2  KT(J) = kt0 + kt1 J + kt2 J^2
//   propeller_kq   kq0 kq1 kq2  KQ(J) likewise
//   propeller_rps  n            revolutions per second                 (default 0)
//   propeller_sense s           +1 right-handed (clockwise seen from aft), -1 left (default 1)
//   propeller_thickness dx      axial extent of the actuator disk [m]  (default max(0.2 D, 4 dx))
//   propeller_inflow wake w     axial inflow Va = (1-w) u              (default, w = 0)
//   propeller_inflow sample d   Va from the fluid velocity on a ring d [m] ahead of the disk
//   propeller_source 0|1        actuator disk in the fluid; 0: thrust (1-t) T on the hull only
//                               (default 1 for NHFLOW and CFD, 0 otherwise)
//   thrust_deduction t          for propeller_source 0                 (default 0)
//
//  rudder (MMG standard method)
//   rudder         xR zR AR Lambda      position (xR < 0 aft) [m], area [m^2], aspect ratio
//   rudder_mmg     tR aH xH eps kappa lR gammaR    (defaults 0.39 0.3 -0.45 L 1.1 0.5 -0.9 L 0.4)
//   rudder_angle   fixed d              rudder angle [deg] (> 0: to starboard)
//   rudder_angle   zigzag d psi [t0]    zig-zag manoeuvre d/psi [deg], starting at t0 [s]
//   rudder_angle   autopilot psi Kp Kd [Ki]   heading autopilot, target heading [deg]
//   rudder_rate    r            maximum rudder rate [deg/s]            (default 15)
//   rudder_max     d            maximum rudder angle [deg]             (default 35)
//   rudder_falpha  f            lift gradient coefficient              (default 6.13 Lambda/(Lambda+2.25))
//   rudder_gamma   gn gp        flow straightening coefficient for beta_R < 0 and > 0
//                               (default: gammaR of rudder_mmg for both)
//   xH and lR are given in units of L; xH is measured from midship (the middle of the
//   waterline), xR from the CoG.
//
//  MMG manoeuvring model (Yasukawa & Yoshimura 2015; nondimensional with L, d and U)
//   mmg_hull       R0 Xvv Xvr Xrr Xvvvv Yv Yr Yvvv Yvvr Yvrr Yrrr Nv Nr Nvvv Nvvr Nvrr Nrrr
//                               hull hydrodynamic derivatives about midship
//   mmg_added_mass mx my Jz     added masses (about midship); solved implicitly by the coupling
//   mmg_hull_depth hT R0 ... Nrrr           the 17 derivatives of mmg_hull at the water depth h/T = hT, one
//   mmg_added_mass_depth hT mx my Jz        line per depth in any order: the coefficients follow the depth
//                               under the ship. h is the still water depth of the solver (still water
//                               level minus bed; NHFLOW, FNPF) at 21 points along the hull, T the
//                               mmg_draft; each point has its coefficients, linear in T/(h-T) between
//                               the rows, those of the ship are their mean. mmg_hull and
//                               mmg_added_mass, when also given, are the values in deep water.
//                               Outside the rows: the nearest row. CFD: one depth, the still water
//                               level above the bottom of the grid. The two tables may have different
//                               depths. Not over the depth: the wake, thrust deduction and rudder
//                               factors, and hybrid_munk. Not in the depth: tide and surge. The force
//                               of the change of the added mass itself (1/2 dmx/dx u^2 in surge) is
//                               left out, as in the coefficients of tests over a flat bed
//   mmg_fluid      0|1|2        0: the hydrodynamic loads of the solver in surge, sway and yaw
//                               (inertial X, Y, N) are replaced by the MMG model; 1: both are
//                               added (default); 2: hybrid with a potential-flow solver (FNPF):
//                               the solver supplies the ideal-fluid loads (added mass and its
//                               velocity terms, Munk moment, waves, drift), the MMG model the
//                               hull derivatives without the Munk moment -(my - mx) u vm (needs
//                               mmg_added_mass for my, mx; no MMG added mass is solved)
//   hybrid_munk    dm           mmg_fluid 2: A22 - A11 [kg] of the Munk moment -dm u vm taken out of
//                               N'v, e.g. the value of the solver's computational hull from a
//                               prescribed drift run (default: my - mx of mmg_added_mass)
//   hybrid_surge   0|1          mmg_fluid 2: 1 adds the MMG surge velocity term my vm r - mx v r
//                               (the ideal-fluid speed loss in a turn) to the MMG loads, for grids
//                               on which the solver does not resolve it (validation 12; default 0)
//   mmg_draft      d            draft for the nondimensionalisation    (default: from the hull)
//   propeller_wake_mmg C1 C2p C2n xP   MMG wake in manoeuvring with wP0 = propeller_inflow wake,
//                               xP: propeller position from midship in units of L
//
//  The ship frame is the body frame of the 6DOF object (x forward, y to port, z up at the start);
//  headings psi are counter-clockwise from x.
//  Output: REEF3D_<model>_6DOF/REEF3D_ship_<n>.dat

class ship : public sixdof_load
{
public:
    
    ship(lexer*, int);
    virtual ~ship();
    
    void add_load(lexer*, const sixdof_rigidbody&, const sixdof_geometry&, sixdof_fluid*, double*) override;
    void actuator_disks(vector<sixdof_actuator_disk>&) const override;
    bool added_mass(const sixdof_rigidbody&, Eigen::Matrix<double,6,6>&) const override;
    void fluid_mask(double*) const override;
    bool in_flow() const override;
    void print(lexer*) override;
    void ckpt_state(std::vector<double>&) const override;
    void ckpt_restore(const std::vector<double>&, size_t&) override;
    
private:
    
    void read(lexer*);
    void ini(lexer*, const sixdof_rigidbody&, const sixdof_geometry&, sixdof_fluid*);
    double cell_size_at(lexer*, const Eigen::Vector3d&) const;
    void steering(lexer*, double, double);
    double propeller_inflow(const sixdof_rigidbody&, sixdof_fluid*, const Eigen::Vector3d&, const Eigen::Vector3d&);
    void depth_table(lexer*);
    void depth_set(lexer*, const sixdof_rigidbody&, sixdof_fluid*);
    void current_set(lexer*, const sixdof_rigidbody&, sixdof_fluid*);
    
    const int id;
    bool initialized;
    bool ck_restored = false;   // restart from a checkpoint: heading and disk thickness of the checkpoint
    
    // hull
    double lpp, S, k, nu, B44, B44q, Cd, thrust, xthrust, zthrust, Ucur[2];
    int friction, nstrip;
    
    // current of the solver at the ship (current_field 1), inertial frame
    int cur_field = 0, hull_flow = 1;
    double Uf[2] = {0.0,0.0}, kf = 0.0;                    // at the CoG, slope of the cross component along the hull [1/s]
    double Cl[3] = {0.0,0.0,0.0}, tCl = -1.0;              // at midship and slope, start of the last time step
    double Dc[3] = {0.0,0.0,0.0};                          // their rate of change seen by the ship
    bool lpp_in, S_in;
    double xa, xf, zw;
    vector<double> xs, dx, T;
    
    // propeller
    bool prop;
    double xp, yp, zp, Dp, hub, kt[3], kq[3], nrps, thick, wake, sample_d, tded;
    int sense, inflow_mode, psource;
    double Va, J, KT, KQ, Tp, Qp;
    sixdof_actuator_disk disk;
    
    // rudder
    bool rud;
    ship_models::rudder_param rp;
    bool rmmg_in;
    int rmode;
    double rcmd, zz_d, zz_psi, zz_t0, ap_psi, ap_Kp, ap_Kd, ap_Ki;
    double rrate, rmax;
    double delta, tlast, psi_c, psi_last, psi0, eint;
    int zz_sign;
    bool zz_started;
    double alphaR, UR, FN, XR, YR, NR, KR;
    
    // MMG manoeuvring model
    bool mmg, mmg_am, pwake_mmg, mmg_draft_in;
    int mmg_fluid;
    double mmgc[17], mmg_mx, mmg_my, mmg_Jz, mmg_d, xm, Umin, rho_am;
    double hyb_dm;   // hybrid_munk: A22 - A11 of the Munk moment taken out (< 0: my - mx)
    int hyb_surge;   // hybrid_surge: the MMG surge velocity term added in mmg_fluid 2
    double wC1, wC2p, wC2n, wxP;
    
    // MMG coefficients over the water depth: rows {h/T, values}, ascending in h/T
    vector<vector<double> > hull_rows, am_rows;
    vector<double> hull_hT, am_hT;
    double hTm, hTmin;      // h/T under the ship: mean and smallest value
    bool depth_uniform, depth_warned;
    double XH, YH, NH, NM;
    bool appr, appr_done;
    double appr_U, appr_tr, appr_tf, Xc, Yc, Nc;
    
    // loads of the last evaluation, ship frame
    double ub, vb, wb, pb, qb, rb_;
    double Re, CF, XF, Ycf, Ncf, Kroll;
    
    ofstream out;
};

#endif
