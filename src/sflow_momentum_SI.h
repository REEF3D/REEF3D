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

#ifndef SFLOW_MOMENTUM_SI_H_
#define SFLOW_MOMENTUM_SI_H_

#include"sflow_momentum_func.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include<array>
#include<vector>
#include<fstream>
#include<functional>
#include<memory>

class si_eta2D;
class sflow_amr;
class sflow_structures;
class sixdof_sflow;
struct sflow_si_nh_lu;

using namespace std;

// ---------------------------------------------------------------------------
// SFLOW semi-implicit free surface (A 210 12/13), theta method (A 227), hydrostatic.
//
// For long simulations (river, tide): the gravity wave speed sqrt(gh) no longer limits
// the time step, only advection does (sflow_timestep_SI, cap A 228).
// Separate from the explicit HLL integrators (sflow_momentum_RK2/RK3), which are not
// touched; the shared stage functions of sflow_momentum_func (ghost cells, velocities,
// relaxation zones) are used as they are.
//
// Prognostic: WL (eta), UH, VH (cell centres) and the face discharges qx, qy
// (slice1/slice2), which carry the mass flux of the continuity equation.
//
// One time step:
//  1. face depth H_f = eta_up + d_f (eta upwind of q^n, max(eta) for q = 0; d_f the mean
//     still water depth, the smaller one next to a dry cell), open faces H_f > A 244,
//     implicit bed friction alpha = 1/(1 + dt gamma), gamma = c_f |u| / H (Manning, A 218 1);
//     the basal friction of the rheology core (W 120) multiplies alpha in step 5 (rheo_friction)
//  2. open boundaries from the ghost cells of ioflow / iowave (bc_setup):
//     discharge (flux given), water level (Dirichlet), radiating (Riemann, Flather, free
//     outflow: q_in = A - B eta^{n+1}, implicit)
//  3. predictor of the explicit terms, SSP-RK2/3 (A 210) with H^n and q^n frozen:
//     UH* = UH^n + dt L(UH),  L = -div(q^n u_upwind) + diffusion + sources
//     (no gravity term, no c in the fluxes: only the advective Courant number counts)
//  4. face predictor, momentum interpolation:  q^ = avg(UH*)  (the cell predictors carry no
//     gravity term of the step; an incremental form q^n + avg(UH* - UH^n) lets cells and faces
//     drift apart and oscillates in steady river flow for theta < 0.6)
//  5. q^E = alpha_f ( q^ - dt g H_f (1-theta_g) grad_f eta^n )
//     theta_g: theta of the gravity term, A 227 in still water, larger in a current (fast_theta); the continuity
//     equation keeps theta
//  6. r(WL(eta^{n+1})) - div( a_f grad_f eta^{n+1} ) = WL^n - dt div( theta q^E + (1-theta) q^n )
//     a_f = theta dt (g theta_g dt alpha_f H_f + K_f)/dxp_f,  K_f: mass flux dissipation (A 231) of the
//     hydrostatic step at faces with Froude number > 0.5, on the jump of the reconstructed levels (dissipation)
//     wetting and drying (A 243 > 0): WL(eta) = max(eta + d, 0), Newton iteration on the
//     wet/dry pattern (Casulli 2009): non-negative water depth, exact volume
//  7. q^{n+1} = q^E - (alpha_f dt g H_f theta_g + K_f) grad_f eta^{n+1}
//  8. WL^{n+1} from the conservative divergence of the face fluxes (exact volume)
//  9. UH^{n+1} = alpha_c ( UH* - dt g H_c (theta_g G_c^{n+1} + (1-theta_g) G_c^n) ),
//     G_c: mean of the open face gradients of the cell
// 10. relaxation zones once per step (eta, U, V), the face discharges follow the change
//
// The compact face gradient in the eta system and in q avoids the checkerboard mode of
// the collocated grid; the cells see the mean of the two face gradients.
// Lake at rest: grad eta = 0, exact for any bathymetry.
//
// Grids: Cartesian and curvilinear (G 50 2, sflow_curv: face lengths and normals, the normal distance of the
// centres; the face discharges are normal to the faces, the gravity term of a cell from the mean normals of its open
// faces per index direction, as nhflow_momentum_SI); multi-block grids (G 50 1) and mesh refinement (G 1): every
// block and every patch has its own object, the stage runner sflow_amr::si_step runs the parts of the step on all
// grids, fills the cells around them in between (the coarse faces next to a patch take its fine fluxes) and solves
// one eta system over the leaf cells of all grids (reefamr_si.cpp).
//
// Non-hydrostatic quadratic pressure (A 220 2/3) (sflow_momentum_SI_nh.cpp): the pressure P^{n+1} fully implicit
// and eta^{n+1} (theta) from one coupled system of the continuity equation and the incompressibility constraint, so
// that neither the gravity nor the dispersive wave speed limits the time step; 1D and 2D, MPI, one Cartesian grid,
// without wetting and drying iteration (A 243 0).
//
// Patch boundary conditions (B 411-422 on B 440-442) on one grid: the patch faces as open boundaries of bc_setup
// (inlet: discharge, outlet with a water level: Dirichlet, outlet: free outflow).
//
// Not yet (stops in check()): Boussinesq (A 220 4); the non-hydrostatic pressure on curvilinear, multi-block and
// refined grids and with the wetting and drying iteration,
// patch boundary conditions with mesh refinement and on multi-block grids, 6DOF / direct forcing, subcycling of the
// refinement (G 7 1), SEASTATE surfbeat.
// ---------------------------------------------------------------------------

class sflow_momentum_SI final : public sflow_momentum_func
{
public:

    // the face discharges of the checkpoint; the time levels (nh_levels), the W tendency, U^{n-1} and the initial guess
    // of the coupled solve hold the step before (a checkpoint written after the first step)
    void ckpt_restored() override { qini = true;  nh_first = false;  nh_x0 = nh;  ho_eo = true; }
    void ckpt_new(lexer*);      // a patch new at the regrid before the checkpoint
    // SFLOW on a device (N 60, sflow_device_si.cpp): the open boundaries of a step, set here from the cells along
    // the edges with bc_setup and handed to the device (sflow_momentum_SI_device.cpp)
    void device_edges(lexer*, fdm2D*, ghostcell*, sflow_device*) override;
    bool device_flows(lexer*, fdm2D*, sflow_device*, double&, double&) override;
    void water_column(lexer*, fdm2D*) override;      // REEF3D::HYDRO losses: WLk = WL
    bool boundary_flow(double &qin, double &qout) override { qin = Qin;  qout = -Qout;  return true; }
    void ckpt_fields(const std::function<void(const char*, char, double*)> &fd, const std::function<void(const char*, char, int*)> &fi) override
    {
        fd("momentum_SI_qx",'S',qx.V); fd("momentum_SI_qxn",'S',qxn.V); fd("momentum_SI_qxE",'S',qxE.V);
        fd("momentum_SI_Hx",'S',Hx.V); fd("momentum_SI_alx",'S',alx.V); fd("momentum_SI_ax",'S',ax.V);
        fd("momentum_SI_kx",'S',kx.V); fd("momentum_SI_gx0",'S',gx0.V); fd("momentum_SI_qy",'S',qy.V);
        fd("momentum_SI_qyn",'S',qyn.V); fd("momentum_SI_qyE",'S',qyE.V); fd("momentum_SI_Hy",'S',Hy.V);
        fd("momentum_SI_aly",'S',aly.V); fd("momentum_SI_ay",'S',ay.V); fd("momentum_SI_ky",'S',ky.V);
        fd("momentum_SI_gy0",'S',gy0.V); fd("momentum_SI_fxU",'S',fxU.V); fd("momentum_SI_fxV",'S',fxV.V);
        fd("momentum_SI_fyU",'S',fyU.V); fd("momentum_SI_fyV",'S',fyV.V); fd("momentum_SI_eta0",'S',eta0.V);
        fd("momentum_SI_WL0",'S',WL0.V); fd("momentum_SI_UH0",'S',UH0.V); fd("momentum_SI_VH0",'S',VH0.V);
        fd("momentum_SI_UHa",'S',UHa.V); fd("momentum_SI_VHa",'S',VHa.V); fd("momentum_SI_UHb",'S',UHb.V);
        fd("momentum_SI_VHb",'S',VHb.V); fd("momentum_SI_UHp",'S',UHp.V); fd("momentum_SI_VHp",'S',VHp.V);
        fd("momentum_SI_WHz",'S',WHz.V); fd("momentum_SI_dUH",'S',dUH.V); fd("momentum_SI_dVH",'S',dVH.V);
        fd("momentum_SI_etaI",'S',etaI.V); fd("momentum_SI_alc",'S',alc.V); fd("momentum_SI_rhs",'S',rhs.V);
        fd("momentum_SI_rhsW",'S',rhsW.V);
        fd("momentum_SI_bdiag",'S',bdiag.V); fd("momentum_SI_tU",'S',tU.V);
        fd("momentum_SI_tV",'S',tV.V); fd("momentum_SI_tUH",'S',tUH.V); fd("momentum_SI_tVH",'S',tVH.V);
        fd("momentum_SI_WLk",'S',WLk.V); fd("momentum_SI_etaB",'S',etaB.V);

        // the state of the step before of the time levels (A 220 2/3, A 210 11: nh_levels) and of the coupled eta-P
        // system (A 220 2/3), so that a restart continues the run
        fd("momentum_SI_qxN",'S',qxN.V); fd("momentum_SI_qyN",'S',qyN.V); fd("momentum_SI_Hxo",'S',Hxo.V);
        fd("momentum_SI_Hyo",'S',Hyo.V); fd("momentum_SI_qxo",'S',qxo.V); fd("momentum_SI_qyo",'S',qyo.V);
        fd("momentum_SI_qxd",'S',qxd.V); fd("momentum_SI_qyd",'S',qyd.V);
        fd("momentum_SI_WLo",'S',WLo.V); fd("momentum_SI_Unm1",'S',Unm1.V); fd("momentum_SI_Vnm1",'S',Vnm1.V);
        fd("momentum_SI_AWo",'S',AWo.V); fd("momentum_SI_nEb",'S',nEb.V); fd("momentum_SI_nEo",'S',nEo.V);
        fd("momentum_SI_nPo",'S',nPo.V); fd("momentum_SI_dNx",'S',dNx.V); fd("momentum_SI_dNy",'S',dNy.V);
        fd("momentum_SI_acU",'S',acU.V); fd("momentum_SI_acV",'S',acV.V); fd("momentum_SI_hoEo",'S',hoEo.V);
        fd("momentum_SI_hoDo",'S',hoDo.V);
    }
	sflow_momentum_SI(lexer*, fdm2D*, ghostcell*, sflow_HLL*, sflow_signal_speed*, sflow_reconstruct*, sflow_diffusion*, sflow_pressure*,
                        solver2D*, solver2D*, ioflow*, sflow_fsf*, sflow_forcing*, sixdof*, bool block=false);
	virtual ~sflow_momentum_SI();

	void start(lexer*, fdm2D*, ghostcell*) override final;

    static void check(lexer*);

    // the parts of one step (step_single runs them in this order on one grid; on a multi-block grid and with mesh
    // refinement the stage runner, sflow_amr::si_step, fills the cells around the grids between them and solves
    // the eta system of all grids together)
    void step_single(lexer*, fdm2D*, ghostcell*);
    void si_restore(lexer*, fdm2D*, ghostcell*);            // the water column of the step before
    void q_fresh(lexer*, fdm2D*, ghostcell*);
    // the face discharges of t^n and the time levels a new patch of the mesh refinement takes from the patches it replaces
    static constexpr int NTL = 9;
    std::array<slice*,NTL> levels() { return {&qx,&qy,&Hxo,&Hyo,&qxo,&qyo,&qxd,&qyd,&WLo}; }
    // the cell values the non-hydrostatic step takes from the step before (A 220 2/3), handed on in the same way
    static constexpr int NTN = 8;
    std::array<slice*,NTN> nh_state() { return {&AWo,&Unm1,&Vnm1,&nEb,&nEo,&nPo,&dNx,&dNy}; }
    bool nh_on() const { return nh; }
    void si_begin(lexer*, fdm2D*, ghostcell*);              // t^n, faces, friction, open boundaries
    void si_stage_vel(lexer*, fdm2D*, ghostcell*, int);     // velocities of predictor stage s
    void si_stage_rhs(lexer*, fdm2D*, ghostcell*, int);     // explicit terms of stage s
    void si_predictor_end(lexer*, fdm2D*, ghostcell*);      // the cell predictor to the faces
    void si_assemble(lexer*, fdm2D*, ghostcell*);           // face predictor and eta-system coefficients
    void si_rhs(lexer*, fdm2D*, ghostcell*);                // right-hand side of the eta system
    void si_end_faces(lexer*, fdm2D*, ghostcell*);          // face discharges
    void si_end_cells(lexer*, fdm2D*, ghostcell*);          // WL, cells, relaxation zones
    void ship_begin(lexer*, fdm2D*, ghostcell*, bool);      // X 10 3: the body to the end of the step (true), the pressure of the step
    int si_stages() const { return rk; }
    void stage_io_si(int, slice*&, slice*&, slice*&, slice*&);     // input and output UH, VH of stage s

    sflow_amr *prun = nullptr;  // level 0 of a multi-block grid or of the mesh refinement: the stage runner
    bool patch = false;         // a block 1.. or a refined patch (no log file)
    bool amrgrid = false;       // one grid of several: the state of t^n of all cells of the arrays (the filled ones)

    // mesh refinement: called by the advection with the face fluxes of UH, VH before the divergence (the coarse
    // faces next to a finer patch take the fine fluxes, a patch records its box faces)
    std::function<void(lexer*, slice&, slice&, slice&, slice&)> fhook;

    friend class sflow_amr;

    // geometry of the horizontal grid (Cartesian or curvilinear): face i+1/2 (dir 1) or j+1/2 (dir 2) of cell (i,j):
    // length, normal distance of the centres, unit normal towards +i / +j; the cell area
    double flen(lexer*, int, int, int);
    double fdn(lexer*, int, int, int);
    void fnorm(lexer*, int, int, int, double&, double&);
    double carea(lexer*, int, int);

private:
    // open boundary face of a domain edge
    enum bc_type {bc_flux=1, bc_level=2, bc_riemann=3, bc_flather=4};

    struct bc_face
    {
        int i,j;        // interior cell
        int cs;         // side: 1 x-, 2 y+, 3 y-, 4 x+
        int type;       // bc_type
        bool section;   // inflow of a river section (ioflow, B 60)
        bool out;       // face of the outflow side (gcslout)
        int fi,fj;      // face index (x-face for cs 1/4, y-face for cs 2/3)
        int gi,gj;      // first ghost cell
        double s;       // inward normal in the face direction (+1 / -1)
        double dxp;     // distance cell centre - ghost centre
        double dxn;     // cell width normal to the face
        double ds;      // face length
        double nx,ny;   // unit normal of the face towards +i / +j
        double qin;     // flux type: inward discharge per width at t^{n+1}
        double A,B;     // radiating: q_in = A - B eta^{n+1}
    };

    void face_depth(lexer*, fdm2D*, ghostcell*);
    // subgrid bathymetry (A 237 1, sflow_subgrid.h), hydraulic structures (A 238 1, sflow_structures.h)
    void face_depth_sub(lexer*, fdm2D*, ghostcell*);
    void friction_sub(lexer*, fdm2D*);
    double sub_alpha(lexer*, double n, double A, double C, double u, double grad, double v, double cl, double cv=0.0);
    void sub_velocity(lexer*, fdm2D*, ghostcell*);
    void sub_velocity_curv(lexer*, fdm2D*, ghostcell*);
    double sub_edge(lexer*, const bc_face&);
    void sub_inflow(lexer*, fdm2D*, ghostcell*);
    void sub_faces(lexer*, fdm2D*, ghostcell*);
    void cell_update_sub(lexer*, fdm2D*, ghostcell*);
    void eta_iterate(lexer*, fdm2D*, ghostcell*);
    sflow_structures *pstruc = nullptr;   // of src_setup
    bool dry_source(lexer*, fdm2D*, int, int);
    void face_weights(lexer*, fdm2D*, int, int, int, double&, double&);    // REEF3D::HYDRO: the cell weights of the face predictor
    void friction(lexer*, fdm2D*);
    void rheo_friction(lexer*, fdm2D*, ghostcell*);
    int rheo_passes(lexer*) const;
    void bc_setup(lexer*, fdm2D*, ghostcell*);
    void bc_method(lexer*);
    void stage_vel(lexer*, fdm2D*, ghostcell*, slice&, slice&);   // (fast flow: see fast_begin)
    void stage_rhs(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&, double);
    void advection(lexer*, fdm2D*, ghostcell*);
    void advection_bcg(lexer*, fdm2D*, ghostcell*, slice&, slice&);
    void face_update(lexer*, fdm2D*, ghostcell*);
    void eta_update(lexer*, fdm2D*, ghostcell*);
    void cell_update(lexer*, fdm2D*, ghostcell*);
    void relax(lexer*, fdm2D*, ghostcell*);
public:
    // the numerical beach once per step: how many times its weights count, so that it damps as much per time as in the
    // explicit step; dte: the step of the explicit scheme (beach_dt)
    static double beach_factor(double dt, double dte);
    static double beach_dt(lexer*, fdm2D*, ghostcell*);
private:
    static double beach_dte;    // ... of level 0, for the patches and blocks too
    void log(lexer*, fdm2D*, ghostcell*);

    void exchange1(lexer*, ghostcell*, slice&);
    void exchange2(lexer*, ghostcell*, slice&);
    void exchange4(lexer*, ghostcell*, slice&);
    double div(lexer*, slice&, slice&);
    double dissipation(lexer*, fdm2D*, int, int, int, double, double, double, double&);
    double adiss;

    // momentum exchange along a hydraulic jump (with A 231, all predictors of the hydrostatic step). A row of cells
    // takes the momentum of the face discharge, upwind: along a jump, where no water crosses from row to row, nothing
    // couples the rows, and small differences of the place of the jump grew into a cross flow (0.3 m/s in a wide
    // frictionless channel at Froude number 4.4 with A 210 12/13, with A 210 11 at larger steps; the carbuncle of shock
    // capturing schemes). The faces across a jump get the dissipation of the Rusanov flux for U and V, there alone:
    //   F_n -= w K (u_R - u_L),   K = H 0.5 (|u| + c), at most 0.2 dn/dt times the smaller depth of the two cells (a
    //   film next to a deep cell cannot take more)
    // w from the larger one of the two cells (shx: a jump along x, for the j-faces; shy along y, for the i-faces):
    // Froude number above 1 in the cell or its neighbour, the flow slows down from the one to the other, and level and
    // depth both rise by the share r of the smaller depth, 0 at r 0.2, 1 at 0.5 (a slope of the bed or a bed step
    // changes only one of the two)
    void jump_cells(lexer*, fdm2D*, ghostcell*);
    double jump_cell(lexer*, fdm2D*, int dir, int, int);
    void jump_exchange(lexer*, fdm2D*);
    bool jmp = false;
    slice4 shx, shy;

    si_eta2D *psi;

    // face discharges (prognostic) and the face quantities of the step:
    // q^n, q^E, depth H_f (0: closed face), friction factor alpha_f, eta-system
    // coefficient a_f, dissipation coefficient K_f, face gradient of eta^n
    slice1 qx, qxn, qxE, Hx, alx, ax, kx, gx0;
    slice2 qy, qyn, qyE, Hy, aly, ay, ky, gy0;

    // advective fluxes of UH and VH
    slice1 fxU, fxV;
    slice2 fyU, fyV;

    // cell state of the step: t^n, RK stages, predictor UH*, increments, implicit eta,
    // friction factor alpha_c, scratch, right-hand side of the eta system
    slice4 eta0, WL0, UH0, VH0, UHa, VHa, UHb, VHb, UHp, VHp, WHz, dUH, dVH, etaI, alc, rhs, rhsW;

    // implicit diagonal of the open boundaries
    slice4 bdiag;
    slice4 wsrc;        // SEASTATE vortex force (A 751 2): the Stokes mass source -div(M) of the step [m/s]
    slice4 hsrc;        // REEF3D::HYDRO: rain and point sources of the step [m/s]
    bool mass_source = false;

    // interior copies kept through the ghost cell update (thin solids, see rk_stage)
    slice4 tU, tV, tUH, tVH;
    // A 233 1: eta^n of the step before and its time, for the start value of the eta solve (eta_guess)
    slice4 etaP;
    slice4 owe;     // A 237 1: the negative rest of the volume of drained cells (eta_update)
    std::vector<slice4*> sfl;               // A 237 1 on several blocks (sflow_amr::si_subfaces): what the cells send,
    std::vector<std::array<int,6>> sring;   // the cells around the grid and the side of their holder behind each of their sides
    double etaP_time, etaP_dt;
    bool etaP_ok;
    void eta_guess(lexer*);

    // water depth at the end of the step, the start of the next step (see start);
    // eta with the boundary values of ioflow / iowave (bc_setup)
    slice4 WLk, etaB;

    vector<bc_face> bcf;
    vector<bc_face> bco;    // open boundary faces closed for the step (dry cell or face): no discharge of t^n either
    int method[5];          // iowave open edge method per side cs (B 520 3-6), 0 none

    double theta, g;
    int rk, wd_iter, wd_cells;
    bool qini;
    bool wini;              // WLk holds the water of a patch new at a regrid (qini: of the step before)
    bool dev_strips = false;    // bc_setup for the device: only the cells along the edges hold the state

    // A 210 11 (inside A210 = 1): one predictor stage, the advection by the BCG scheme with its source term (as NHFLOW
    // A 510 11), the time levels of nh_levels also without the non-hydrostatic pressure (tlev); bcA: the cells the BCG
    // slopes may use
    bool onestep = false, tlev = false;
    slice4 bcA;
    // A 210 11: a wall face (solid, outside the domain, no open boundary) counts in the cell momentum with the term
    // that keeps the normal velocity there at zero (cell_update: g H d_n eta = the sources normal to the wall, zero in
    // free waves) and a zero non-hydrostatic face term (nh_cell; the BCG source term: the mirrored level); bcS: the
    // open sides; FSx, FSy: the sources of the predictor stage (wind, Coriolis, atmospheric pressure, ...) per unit
    // area, as F, G
    slice4 bcS;
    // A 221 2 (sflow_drywall.h): the cells for which dry land next to them is a wall (drywall_cells, every step)
    slice4 dwC;
    bool dw_told = false;
    void drywall_cells(lexer*, fdm2D*, ghostcell*);
    slice4 FSx, FSy;
    slice4 fwx, fwy, wshare;        // subgrid bathymetry (A 237 1): wave force of the cells (A 750), wet share of the cells (wind)
    double sub_wave(lexer*, fdm2D*, int dir, double nx, double ny);
    slice4 msx, msy;                // subgrid bathymetry: Stokes transport of the waves through the faces (A 751 2)
    void sub_stokes(lexer*, fdm2D*, ghostcell*);
    // A 210 11 with A 220 2/3: the non-hydrostatic increment of the cell momentum of the step before (nh_cell), the
    // NH part of the BCG source term
    slice4 dNx, dNy;
    void wall_sides(lexer*);
    double wall(lexer*, int, int, int);

    // the face depth of the gravity term (the multilayer flux of Popinet 2020, as NHFLOW v12; mlflux_faces): between two
    // wet deep cells (WL > 10 A 244, fluid cells of the grid or of the neighbouring ranks) the face depth Hx, Hy is the
    // mean of the two cell depths (mfx, mfy = 1), so that g H_f (eta_R - eta_L) is a difference of g h^2/2 over a flat
    // bed and the momentum is conserved across a bore; the cell takes the mean of H_f times the face gradient of these
    // faces
    slice1 mfx;
    slice2 mfy;
    void mlflux_faces(lexer*, fdm2D*, ghostcell*);

    // time levels of the SSP-RK predictors (A 210 12/13): the velocities of a later stage carry the acceleration of
    // the gravity term at t^n (acU, acV: H^n times the source term of the BCG face values of A 210 11, stage_accel) up
    // to the time of the stage, on the depth of that time (RK2 stage 2, RK3 stage 2: t^{n+1}, WLq; RK3 stage 3:
    // t^{n+1/2}, WLh); the stages advect with q^n; stc the time of the stage in dt
    slice4 acU, acV;
    double stc = 0.0;
    void stage_accel(lexer*, fdm2D*, ghostcell*);

    // the source term of the BCG face values (A 210 11) and of the stage acceleration (A 210 12/13) at t^n:
    // src_setup (the cells the slopes may use, bcA; the open sides, wall_sides; eta^n and the non-hydrostatic increment
    // of the neighbouring ranks), then src_cell
    void src_setup(lexer*, ghostcell*, sflow_structures*);
    bool src_ok(int, int);
    bool src_ok(int, int, int side);
    double src_lev(int, int);
    double src_nh(lexer*, int, int, int);
    double src_nlev(lexer*, int, int, int);
    // REEF3D::HYDRO: the share of the level difference across the face to (an,cn) that acts on cell (a,c), (ao,co) opposite
    double fall(lexer*,int,int,int,int,int,int);
    double fall_lev(lexer*,int,int,int,int,int,int);
    double src_cell(lexer*, int, int, int);
    bool fallb = false;     // REEF3D::HYDRO rain and point sources: the falls over bed steps (fall)
    bool tl12 = false;      // A 210 12/13 with the second-order time levels (not with REEF3D::HYDRO)

    // fast flow with the SSP-RK predictors (A 210 12/13, hydrostatic; A 236 1). The stages advect UH, VH with the
    // discharge q^n and the velocities on the depth H^n. Linearised around a uniform flow U, H the flux q u is
    // U q' + U (UH)' - U^2 h': only the second term moves with the stages, the other two are those of t^n for the whole
    // step (forward Euler). A wave of 4-6 cells is then amplified by 6-10 % per step at a flow Courant number of 0.5
    // and by 12-23 % at 0.8 for Froude numbers from 0.3 to 4 (von Neumann analysis of the step with the linear fifth-order upwind
    // face values, theta 0.55). In a river the implicit gravity term and the bed friction damp it (dt gamma of order
    // 0.1-1); in fast flow down a steep slope they do not (dt gamma of order 0.01, and a larger theta amplifies more
    // above Froude number 1: at 2.5 and 0.8, 15 % with theta 0.5, 44 % with theta 1): short waves grow towards the
    // outflow (slope 0.1, Froude number 2.6: depth 0.7-12 m around the normal depth of 2.13 m). With the time levels of tl12 (depth and acceleration of the stage time, but
    // q^n) the amplification is larger for Froude numbers above 1 (64 % per step at 2.5 and 0.8).
    // In fast flow the later stages therefore advect with the whole state of the stage time ts dt:
    //   discharge  q_s = q^n + w_f ( mean(UH_s - UH^n) + ts (alpha_f (q^n - dt g H_f grad_f eta^n) - q^n) )   (fast_discharge)
    //   depth      H_s = H^n - ts dt div(q^n)                                                                (fast_depth)
    //   velocity   u_s = (UH_s + ts dt a^n)/H_s,  a^n the acceleration of gravity and bed friction (stage_accel)
    // each weighted with w against what the stage has otherwise (stage_vel, fast_depth). The stages are then an
    // explicit predictor of the shallow water equations that only the advective fluxes see; the gravity term of the
    // step stays implicit and the continuity equation keeps q^n and WL^n (the volume is exact as before).
    // Amplification 1.000-1.005 up to a flow Courant number of 0.85 for Froude numbers 0.03-4 (RK3); the momentum of
    // the stages now moves with 2u, so the flow Courant number of the fast cells is at most 0.8 with RK3 and 0.5 with
    // RK2 (sflow_timestep_SI::flowfac_cell).
    // The weight w of a cell (fwc, fast_weight) from its Froude number at t^n: 0 up to 0.5, 1 from 1.0, in wet cells
    // deeper than 10 A 244 and the thin-water depth A 232; w_f of a face: the mean of its two cells where both have a
    // weight. Slow flow (w = 0) keeps the step as it was: with a gravity wave Courant number of 10 the explicit
    // acceleration over the step is no predictor of the state (fast_weight). A 236 2 adds the slow cells where the
    // step resolves the gravity waves.
    bool fast = false;
    double fts = 0.0;       // the time of the stage in dt (0 in the first stage)
    slice4 fwc, hst;
    slice1 qxs;
    slice2 qys;
    void fast_begin(lexer*, fdm2D*, ghostcell*);

    // theta of the gravity term in a current (A 210 11-13, hydrostatic; A 236 above 0). Linearised around a uniform flow
    // U, H, the advection of the step holds the discharge (A 210 12/13) or the depth of t^n: a forward Euler part that
    // feeds the waves running downstream, most those of 4-12 cells. At a flow Courant number of 0.3-0.5 a ripple grew
    // by up to 6 % per step with A 210 12/13 (Froude numbers 0.3-0.7) and by up to 5 % with A 210 11 (0.3-0.6, at its
    // default N 47 0.5). The modified equation of the step gives the theta of
    // the gravity term that takes this part away for the wave running downstream, with Fr the Froude number:
    //   A 210 12/13:  theta_g = 0.5 + Fr (1 + Fr/2)/((1 + Fr)(2 - Fr^2)),  less what A 227 above 0.5 damps already:
    //                 theta_g = theta + Fr (1 + Fr/2)/(1 + Fr) - (theta - 0.5)(2 - Fr^2)
    //   A 210 11:     theta_g = theta + 0.6 Fr^2 (the BCG face values are centred in time; fitted to the growth measured)
    // at least theta, at most 1, faded out with the weight of the stage state of fast flow (fast_weight, Froude number
    // 0.5-1), which has no such part. thg: theta_g of the cells from the state of t^n, a face takes the mean of its two
    // cells. Only the gravity term of the momentum has it: the continuity equation keeps theta, so that the volume stays
    // exact, the eta system symmetric, and still water and a steady flow (the same gradient at t^n and t^{n+1}) do not
    // see it. Not with
    // the coupled non-hydrostatic step (A 220 2/3: no growth there), ships (X 10), the subgrid bathymetry (A 237), the
    // basal friction of the rheology (W 120) and in thin water (10 A 244, A 232).
    slice4 thg;
    void fast_theta(lexer*, fdm2D*, ghostcell*);
    void fast_depth(lexer*, fdm2D*, ghostcell*);
    void fast_discharge(lexer*, fdm2D*, ghostcell*, slice&, slice&);

public:
    static double dissipation_on(lexer*);   // the coefficient of the mass flux dissipation (A 231)
    static double fast_weight(lexer*, double fr, double cg);
    static bool fast_on(lexer*);
    static bool thg_on(lexer*);             // theta of the gravity term in fast flow (fast_theta)
    static double gravity_theta(lexer*, double fr);

private:

    // fourth-order horizontal operators on one uniform Cartesian grid (sflow_momentum_SI_ho.cpp, as NHFLOW v15 / 0004):
    // hoC the wet deep fluid cells of the stencils (with those of the neighbouring ranks), hoEx eta^{n+1} extrapolated
    // from t^n and t^{n-1} (hoEo; hoDo the still water depth of t^{n-1}) for the explicit part of its gradient, cx0, cy0 that explicit part of the faces
    bool ho = false, ho_ux = false, ho_uy = false, ho_grid = false, ho_eo = false;
    slice4 hoC, hoEx, hoEo, hoDo;
    slice1 cx0;
    slice2 cy0;
    void ho_begin(lexer*, fdm2D*, ghostcell*);
    bool ho_face(lexer*, int, int, int);
    bool ho_cell(lexer*, fdm2D*, int, int, int);
    void ho_gradient(lexer*, fdm2D*, int, double&, double&);
    double ho_pred(lexer*, int, slice&);
    void ho_phi_corr(lexer*, fdm2D*, ghostcell*);

    double Qin, Qout;       // discharge over the open boundaries of the step (theta weighted)
    double vrelax;          // volume change of the relaxation zones of the step
    ofstream silog;

    // non-hydrostatic quadratic pressure (A 220 2/3) in the coupled eta-P system (sflow_momentum_SI_nh.cpp)
    //  qxN, qyN: the non-hydrostatic part of the face discharges of the step (pressure gradient, bed pressure,
    //            A 220 3 dispersion term), added to q in face_update and, as the mean of the faces, to UH, VH
    //  phiN: bed acceleration Dw_b/Dt of the step (the acceleration of the previous step), WHp: WH predictor
    //  Lc0 : h^3 lap(eta^n) of the A 220 3 dispersion term, Unm1, Vnm1: U^{n-1}, V^{n-1} of the cells
    //  time levels of the nonlinear terms (nh_levels): face and cell depths of the gravity and A 220 3 terms at
    //  t^{n+1/2} (Hx, Hy, WLh), the depth of the pressure terms and of the constraint at t^{n+1} (WLq), the discharge
    //  of the advection at t^{n+1/2} (qxa, qya), all extrapolated from t^n and t^{n-1} (Hxo, Hyo, WLo, qxo, qyo);
    //  W advection Adams-Bashforth 2 (AWo: the tendency of the previous step)
    //  face coefficients of the step (nh_solve): q_NH = -R P_R + L P_L + B (L_R - L_L) + c0
    bool nh = false;
    double cb, cwn, adisp, Bdisp;
    // a step of the bed steeper than this per cell (|d_R - d_L| > nh_steep dx) is a wall for the non-hydrostatic pressure
    // terms of the face and for the bed slope of the constraint (sflow_momentum_SI_nh.cpp, nh_assemble)
    static constexpr double nh_steep = 2.0;
    slice1 qxN, Hxo, qxo, qxa, qxd, nxR, nxL, nxB, nx0, kxEL, kxER, kxPL, kxPR, kx1, kx2;
    slice2 qyN, Hyo, qyo, qya, qyd, nyR, nyL, nyB, ny0, kyEL, kyER, kyPL, kyPR, ky1, ky2;
    slice4 phiN, WHp, Lc0, Unm1, Vnm1, WLh, WLo, AWo, WLq;
    slice4 nPW, nEb, nEo, nPo, nU, nV, nUs, nVs, nA, nsx, nsy, nE, nP, nL, nZ, nAE, nAP, nBE, nBP;   // scratch of the solve
    slice4 nGx, nGy;    // curvilinear grid: the depth gradient of the cells (bed acceleration phi)
    // the slope term of the constraint with the change of eta over the step, implicit: - (U* d/dx + V* d/dy)(eta^{n+1} - eta^n);
    // per cell (IJ) the coefficients of eta of the cell and of its east, west, north and south neighbour (nh_assemble)
    std::vector<double> nh_sz;
    bool nh_first = true, nh_krylov = false, nh_x0 = false;
    int nh_cells_active = 0, nh_iter = 0, nh_wd_iter = 0, nh_wd_dry = 0;
    double nh_time = 0.0;
    std::shared_ptr<sflow_si_nh_lu> nhlu;
    void nh_ini(lexer*);
    void nh_levels(lexer*, fdm2D*, ghostcell*);
    int nh_active(lexer*, fdm2D*, int, int);
    void nh_predictor(lexer*, fdm2D*, ghostcell*);
    void nh_solve(lexer*, fdm2D*, ghostcell*);
    void nh_assemble(lexer*, fdm2D*, ghostcell*);    // nA, face and cell coefficients of the coupled system
    double nh_slope(lexer*, int, int, slice&);         // the implicit slope term (nh_sz) of a cell field
    void nh_cell(lexer*, fdm2D*, ghostcell*);

    // ship waves (X 10 3): the pressure of the moving body as the surface level it holds, in the face predictor and
    // the cell momentum with the gravity term
    bool ship = false;
    // X 402 2/3: the stiffness of the rigid hull, its draft less its position, its draft, its pressure head at t^n (ship_level)
    bool hull = false;
    slice4 hkr,hzd,hdr,he0;
    slice4 kjx,kjy;                 // subgrid bathymetry (A 237 1): the part of the eta difference the slopes explain (dissipation), per face
    double sub_kflux(lexer*, fdm2D*, int dir);
    void hull_level(lexer*, fdm2D*);
    slice& hull_eta(lexer*);
    void hull_cross(lexer*, fdm2D*, ghostcell*);
    void hull_cross_grid(lexer*, fdm2D*, ghostcell*, sixdof_sflow*);
    void cell_faces(lexer*, fdm2D*, ghostcell*);
    // spn: ... at t^n, with the water level of t^n in the source term of the predictor (src_lev)
    slice4 sps, spn;
    void ship_level(lexer*, fdm2D*, ghostcell*);

    // the coupled system on the grids of the mesh refinement (sflow_momentum_SI_nh_amr.cpp; sflow_amr::si_nh_solve
    // runs the composite solve over the leaf cells of all grids): per grid the cell terms, the h^3 lap(eta) term and
    // the face discharges of (nE, nP), the rows, the preconditioner of the grid and the face terms of the solution
    //  nF1x/y: face discharges with the constants of the mass row, nF2x/y: with all constants (the constraint)
    slice1 nF1x, nF2x;
    slice2 nF1y, nF2y;
    slice4 nH3, nW2, nCs, nRm, nRc, nZE, nZP;
    std::vector<char> nh_own;              // the own cells of the solve (nh_amr_prec_setup)
    std::vector<int> nh_cq;                // the cells in SLICELOOP4 order (nh_amr_prec_setup)
    std::vector<double> nh_dxn, nh_dyn;    // their widths
    std::vector<double> nh_lc;             // the coefficients of lap(nE) of the cells (nh_amr_cells)
    std::vector<int> nh_lq;                // the leaf cells of the solve (nh_amr_leaf)
    std::vector<double> nh_ldx, nh_ldy;    // their widths
    bool nh_rb1 = true, nh_rb2 = true;     // the V-cycle hierarchies of the preconditioner: rebuilt after nh_amr_prec_setup
    void nh_amr_cells(lexer*, fdm2D*);
    void nh_amr_guess(lexer*, fdm2D*);
    void nh_amr_lap(lexer*, ghostcell*);
    void nh_amr_faces(lexer*, bool affine);
    void nh_amr_leaf(lexer*, const std::vector<int> &leaf);   // the leaf cells (i, j pairs) for nh_amr_rows
    void nh_amr_rows(lexer*, fdm2D*, bool affine, double *y);   // mass rows and constraints of all leaf cells
    void nh_amr_prec_setup(lexer*, ghostcell*, const std::function<bool(int,int)> &own);
    void nh_amr_prec(lexer*, ghostcell*, const std::function<bool(int,int)> &own);
    void nh_amr_finish(lexer*, fdm2D*, ghostcell*);
    int nh_amr_wetdry(lexer*, fdm2D*, const std::function<bool(int,int)> &leaf);

    // rheology core (W 120, rheo_friction): the frictionless estimate of the new cell momentum, UH* - dt g H G(eta),
    // the factors of friction() (Manning) of the step; rpass: the pass of the step (0: eta^n, then eta^{n+1} of the
    // pass before)
    slice4 rUH, rVH, rlc;
    slice1 rlx;
    slice2 rly;
    int rpass = 0;
};

#endif
