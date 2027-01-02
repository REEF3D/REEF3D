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

#ifndef FNPF_6DOF_H_
#define FNPF_6DOF_H_

#include<Eigen/Dense>
#include"increment.h"
#include"fnpf_body.h"
#include"slice4.h"
#include<vector>

class lexer;
class fdm_fnpf;
class ghostcell;
class solver;
class fnpf_laplace;
class fnpf_fsf;
class fnpf_bed_update;
class fnpf_fsf_update;
class sixdof_obj;
class sixdof_obj_fnpf;
class slice;
class fnpf_amr;
class sixdof_external;

using namespace std;

// Resolved rigid bodies in REEF3D::FNPF (X 10 1), driven by the shared 6DOF kernel.
//
// Geometry: vertical ray cast of the trimesh per sigma column -> body nodes (FBF),
// staircase Neumann faces in the Laplace matrix, body footprint where the
// free-surface node lies inside the body. In the footprint eta and Fifsf are a
// smooth (harmonic) extension of the surrounding free surface, so the sigma grid
// stays regular; they carry no physics there.
//
// Loads: psi = phi_t is solved with the same operator as phi,
//   psi_0: Dirichlet phi_t at the free surface (from the RK tendencies), Neumann
//          w x (w x r).n on the hull (m-terms neglected)
//   psi_j: Dirichlet 0, Neumann N_j (unit modes) -> added mass A_ij
// and the body is advanced with (M + A) a = F_0 + F_ext, stage-synchronous with
// fnpf_RK3 or fnpf_RK4. A is refreshed once per time step (first stage).
//
// Coupling to the time stepping only through the fnpf_body hooks: stage(), surface(),
// and a decorated Laplace solver (geometry before, body-band extrapolation after the
// phi solve). The psi solves use the undecorated solver.

// one grid of the body: level 0, or (mesh refinement) a patch of fnpf_amr
struct fnpf_6DOF_grid
{
    lexer *p = nullptr;
    fdm_fnpf *c = nullptr;
    fnpf_fsf *pf = nullptr;
    int id = -1;                    // fnpf_amr grid id, -1: level 0
    int serial = -1;                // fnpf_amr patch serial number (the grid follows its patch)
    bool fresh = false;             // body geometry not yet built
    bool l0 = true;                 // level 0: MPI exchange and global reductions; patch: local
    double *psi0 = nullptr;
    double *psi[6] = {nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};
    // several bodies (X 20): the unit modes of the bodies 1, 2, ... [6*(nb-1)+m] (body 0: psi), each
    // body's own last solution as the start value of its next unit-mode solve
    vector<double*> psib;
    double *cal[6] = {nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};    // X 36 1: scratch of the calibration
    double *zero = nullptr;
    vector<int> hullcol;            // the columns (i, j) within 2 of one with a body node or a closed face
    vector<char> hullmark;
    bool hullknown = false;         // hullcol of the current body nodes (hull_columns)
    vector<int> bodybox;            // the columns i0, i1, j0, j1 with a node of body nb [4*nb+..] (geometry)
    const int* box(int nb) const {return bodybox.empty() ? nullptr : &bodybox[4*size_t(nb)];}
    // the CPU, level 0: the columns around the hulls (i0, i1, j0, j1 per body, ghost columns too) outside of which the body
    // fields are 0, and their mask (0 within, 127 outside; IJ); empty: the whole grid (fnpf_6DOF::window)
    vector<int> win;
    vector<signed char> winmask;
    int *mark = nullptr;
    vector<int> todo;               // scratch: the open body nodes (extrapolate, body_velocities), the footprint columns
    slice4 *foot = nullptr, *psiD = nullptr, *zeroslice = nullptr, *eta_ext = nullptr, *fi_ext = nullptr;
    bool ext_ini = false;
    int footcount = 0;
    // enclosed fluid pockets of the hull (close_pockets): visit stamps, the stamp, the nodes closed so far
    std::vector<int> pocket_seen;
    int pocket_stamp = 0;
    long pockets_closed = 0;
    fnpf_bed_update *pbed = nullptr;
    fnpf_fsf_update *pvel = nullptr;
    slice *Keta = nullptr, *Kfi = nullptr;      // patch: tendencies of the current stage
    // X 35: the last two solutions of every kind of psi solve (slot: the stage of psi_0, a unit
    // mode, the stage of a finest-level psi_0) and their times, the initial guess of the next one
    // of the kind by linear extrapolation (psi_guess, psi_record)
    std::vector<double*> h1, h2;
    std::vector<double> ht1, ht2;
};

// X 30: the tolerance of a psi solve, set for the solve and restored after it (fnpf_6DOF.cpp)
class fnpf_psi_tol
{
public:
    fnpf_psi_tol(lexer*);
    ~fnpf_psi_tol();
private:
    lexer *p;
    const double n44;
    const bool stage;    // A 430: the psi solves keep N 44 (fnpf_laplace_cds2::stage_tol off for them)
};

class fnpf_6DOF : public fnpf_body, public increment
{
public:
    fnpf_6DOF(lexer*, fdm_fnpf*, ghostcell*);
    virtual ~fnpf_6DOF();
    
    // fnpf_body hooks
    void initialize(lexer*, fdm_fnpf*, ghostcell*) override;
    void stage(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, slice&, slice&, int) override;
    void surface(lexer*, fdm_fnpf*, ghostcell*, slice&, slice&, int, int) override;
    void velocity(lexer*, fdm_fnpf*, ghostcell*) override;
    fnpf_laplace* laplace(fnpf_laplace*) override;
    void solve_pre(lexer *p, fdm_fnpf *c, ghostcell *pgc) override {pre_solve(p,c,pgc);}
    void load_columns(lexer*, ghostcell*, std::vector<unsigned char>&) override;
    void solve_post(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *f) override {post_solve(p,c,pgc,f);}
    slice* footprint_mask() override;
    void set_psi_solver(const psi_solver &ps, const psi_data &pd) override {devpsi = ps; devdata = pd;}
    
    // mesh refinement (fnpf_amr)
    bool present() const override {return true;}
    void amr_attach(fnpf_amr*) override;
    void amr_grids(lexer*, ghostcell*) override;
    void amr_geometry(lexer*, fdm_fnpf*, ghostcell*) override;
    void amr_post_solve(lexer*, fdm_fnpf*, ghostcell*, double*) override;
    void amr_surface(lexer*, ghostcell*, int, slice&, slice&, int) override;
    void amr_bodies(vector<sixdof_obj*>&) override;
    
    // mesh refinement with subcycling (fnpf_amr G 7 1, fnpf_6DOF_sub.cpp): the finest level
    // advances the body with its stages and the loads of a psi solve on its patches; level 0
    // (the loads and the added mass of all grids at the start of its step) and the levels in
    // between step with a predicted copy
    void amr_save();
    void amr_restore(lexer*, ghostcell*);
    void amr_sub_predict(lexer*, ghostcell*, int, double, double);
    void amr_sub_finest(lexer*, fdm_fnpf*, ghostcell*, int, int, double, double, bool, bool);
    void amr_geometry_level(lexer*, ghostcell*, int);
    void amr_post_solve_level(lexer*, ghostcell*, int);
    
    // used by the decorated Laplace solver around the phi solve:
    // body geometry on the new sigma grid, then extrapolation of the body band
    void pre_solve(lexer*, fdm_fnpf*, ghostcell*);
    void post_solve(lexer*, fdm_fnpf*, ghostcell*, double*);
    
    // checkpoints (P 48, I 45, fnpf_6DOF_ckpt.cpp)
    void ckpt_state(lexer*, std::vector<double>&) override;
    bool ckpt_restore(lexer*, ghostcell*, const std::vector<double>&) override;
    void ckpt_rank_state(std::vector<double>&) override;
    void ckpt_rank_restore(const std::vector<std::vector<double>>&) override;
    void ckpt_fields(const ckpt_fd&, const ckpt_fi&) override;
    void amr_ckpt_fields(lexer*, const ckpt_fd&, const ckpt_fi&) override;
    void amr_ckpt_grids(lexer*, ghostcell*) override;
    
    bool initialized;
    
private:
    psi_solver devpsi;      // N 60 1, 2: the psi solves on the device (solve_psi)
    psi_data devdata;       // ... the free-surface value of psi_0 (forces)
    bool dev_D = false;     // ... made by devdata for the solve
    void geometry(fnpf_6DOF_grid&, ghostcell*);
    void extrapolate(fnpf_6DOF_grid&, ghostcell*, double*);
    void close_slivers(fnpf_6DOF_grid&, ghostcell*);
    void close_pockets(fnpf_6DOF_grid&, double *FBF);
    void body_velocities(fnpf_6DOF_grid&, ghostcell*);
    void hull_velocities(fnpf_6DOF_grid&);
    void hull_columns(fnpf_6DOF_grid&);
    bool deck_source(fnpf_6DOF_grid&, slice &eta, slice &Fifsf, int s);
    int stage_now = 0;
    // the water around the bodies whose momentum gives the part rho/2 |u|^2 of the loads
    void momentum_zones(lexer*, ghostcell*);
    void ini(lexer*, fdm_fnpf*, ghostcell*);
    void sigma_aspect(lexer*, fdm_fnpf*, ghostcell*);   // top sigma layer against the finest cell at the bodies, X 47 auto
    void forces(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, slice&, slice&, int);
    void forces_amr(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, slice&, slice&, int);
    void motion(lexer*, fdm_fnpf*, ghostcell*, int);
    void footprint(fnpf_6DOF_grid&, ghostcell*, slice&, slice&, int, int);
    void solve_psi(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_laplace*, fnpf_fsf*, double*, slice&, int);
    void solve_psi_amr(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, int, bool, int, int nb=0);
    // X 36: the unit mode m of body nb on the patches of its window only (wout[nb]: the patches outside,
    // 1); the windows of all bodies at an added-mass refresh (windows): per body the patches that reach
    // into its zone (fnpf_amr::zone_box), whether it has one on some rank (wok; without: the solve on all
    // grids), and whose zones they reach (wmeet[nb*nbody+nb2]: the cross added mass of nb2 from the modes
    // of nb, 0 otherwise)
    void solve_psi_window(lexer*, fdm_fnpf*, ghostcell*, int, int, int);
    void windows(lexer*, ghostcell*);
    bool win_on(lexer*) const;
    vector<vector<char>> wout, wgp;
    vector<int> wmeet;
    vector<char> wok;
    // X 36 1: the calibration of the windows (at the first added mass with windows, after a new layout of
    // the patches, every X 37 refreshes): every body also solves its unit modes on all grids (solve_psi_cal,
    // fnpf_6DOF_grid::cal: scratch arrays outside its window), the differences of the added mass (own
    // block cal_dA, cross blocks cal_dC) to the window solves are kept and added to the window results
    // until the next calibration
    void solve_psi_cal(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, int, int);
    vector<Eigen::Matrix<double,6,6>> cal_dA, cal_dC;
    bool cal_have = false, cal_stale = false;
    int am_refreshes = 0, cal_refresh = -1;
    // X 35: the initial guess of a psi solve of kind slot at time t from the last two of the kind
    // (psi_slot: 0-3 psi_0 of the stage, 4-9 the unit modes, 10-13 psi_0 of a finest-level stage,
    // 14 + 6 (nb-1) + m the unit modes of the bodies nb = 1, 2, ...)
    static int psi_slot(int m, int iter, bool level, int nb=0) { return m>=0 ? (nb==0 ? 4+m : 14+6*(nb-1)+m) : (level ? 10+iter : iter); }
    double psi_time(lexer*, int) const;
    void psi_guess(fnpf_6DOF_grid&, int, double*, double);
    void psi_record(fnpf_6DOF_grid&, int, const double*, double);
    // the unit mode m of body nb on grid G (allocated when missing)
    double* mode_array(fnpf_6DOF_grid&, int nb, int m);
    // start value of the rotation mode m (3-5) of body nb on grid G: its last solution moved to the new
    // centre of gravity with the translation modes tr of this refresh (d: c now - c of the last one)
    void mode_shift(fnpf_6DOF_grid&, int nb, int m, double *const *tr, const Eigen::Vector3d &d);
    void zero_face(fnpf_6DOF_grid&, int lim=-1);
    // FNPF on a device with resolved bodies (fnpf_RK3_device.cpp): the device's column mask (fdm_fnpf::colmask: the
    // Chebyshev distance in columns from the columns with a body node of the last geometry, set while the device
    // calls the body). While it is set the loops over the grid visit only the columns within lim of the body: the
    // body nodes (mask 0) and their neighbours; nullptr (the CPU, a patch): the whole grid
    const signed char* band(const fnpf_6DOF_grid &G) const;
    // the same for the loops that only need the body columns and their neighbours: the device's mask, on the CPU that of the
    // windows of the hulls (window), nullptr: the whole grid
    const signed char* near(const fnpf_6DOF_grid &G) const;
    void window(fnpf_6DOF_grid&);
    static const int win_m = 6;
    // a body moves less than band_geo columns between two geometries; geometry() checks it (geo_full: the last ray
    // cast found a body column beyond it, the loops of that geometry over the whole grid)
    static const int band_geo = band_r/2;
    bool geo_full = false;
    void exchange_face(fnpf_6DOF_grid&, ghostcell*);
    void waterline_speed(fnpf_6DOF_grid&, ghostcell*);
    // the velocity of the surface ahead of the waterline of a body, by stations along it (water_ahead, from level 0)
    struct wl_water
    {
        double x0=0.0, y0=0.0, c=1.0, s=0.0, a=0.0, b=0.0;  // hull_frame
        int n = 0;                      // stations, 0: no surface ahead known
        std::vector<double> st;         // [8*m+..] across the body: the point on the one side, on the other, there u, v, w each
        void at(double x, double y, bool d3, double *u) const;
    };
    std::vector<wl_water> ahead;
    void water_ahead(fnpf_6DOF_grid&, ghostcell*);
    void free_grid(fnpf_6DOF_grid&);
    void amr_fresh(ghostcell*);
    void grid_fields(fnpf_6DOF_grid*, const ckpt_fd&, const ckpt_fi&);
    bool ckpt_grids = false;        // restart: the body grids of the patches wait for their arrays
    bool amr_on() const;
    bool amr_sub() const;
    void forces_level(lexer*, fdm_fnpf*, ghostcell*, int, int);
    
    vector<sixdof_obj_fnpf*> fb_obj;
    int nbody;

    // external dynamics (6DOF_external.h, e.g. REEF3D::CORAL with fluid_body in coral.txt): the
    // bodies follow the external solver, their loads and added mass go to it (fnpf_6DOF_external.cpp)
    void ext_connect(lexer*, ghostcell*);
    void motion_external(lexer*, fdm_fnpf*, ghostcell*, int, bool output=true);
    void ext_predict_copy(lexer*, ghostcell*, int, double, double);
    void ext_loads(lexer*, fdm_fnpf*, ghostcell*, double, bool, bool);
    void ext_stage_nodes(lexer*, int, double&, double&) const;
    sixdof_external *pext = nullptr;
    bool ext_checked = false;
    bool ext_twoway = false;        // at least one body two-way (the external solver steps inside the step)

    // several bodies (X 20): cross added mass A_ij (load on body i from the unit modes of body j),
    // refreshed with the unit-mode solves at the first stage, used in the coupled solve of motion()
    std::vector<Eigen::Matrix<double,6,6>> Across;

    // terminal: one line per step with the psi solves of the bodies (pressure, added mass) and their Laplace
    // iterations (psi_report) instead of the loads and poses of every body
    int psi_solves = 0, psi_itmax = 0;
    long long psi_iter = 0;
    void psi_count(int it) {++psi_solves; psi_iter += it; psi_itmax = it>psi_itmax ? it : psi_itmax;}
    void psi_report(lexer*, ghostcell*);
    // the time of the loads since the start (all ranks, the maximum printed): the whole of forces,
    // forces_amr and forces_level, of it the psi solves, of these the body-band extrapolation
    double t_loads = 0.0, t_psi = 0.0, t_band = 0.0;

    // X 28: the added mass (unit-mode solves, cross terms) every X 28 steps, earlier when a body has
    // moved by more than X 29 since (am_due); the step and the poses of the last one
    bool am_due(lexer*, int);
    int am_count = -1;
    std::vector<Eigen::Vector3d> am_c, am_ang;
    void motion_coupled(lexer*, fdm_fnpf*, ghostcell*, int, bool);
    // the force log with the loads from the accelerations: the loads of the first stage are due until they are
    // known (external dynamics: after the last stage)
    void print_forces(lexer*);
    void deck_warning(lexer*, ghostcell*);
    int deck_warned=0;     // bodies warned of (X 27 0)
    // the load on body i from the accelerations of the free DOFs of all bodies (oneway: of the one-way bodies of
    // the external dynamics only): - A_ii a_i - sum_j A_ij a_j
    Eigen::Matrix<double,6,1> acceleration_load(lexer*, int i, bool oneway) const;
    bool force_due = false;
    std::vector<Eigen::Matrix<double,6,1>> force_acc;   // external dynamics: the accelerations of the one-way bodies
    int gcval;
    double *psi0;
    double *psi[6];
    double *zero;
    int *mark;
    slice4 foot,psiD,zeroslice;
    slice4 eta_ext,fi_ext;
    
    fnpf_bed_update *pbed;
    fnpf_fsf_update *pvel;
    fnpf_laplace *plap;
    
    // level 0 and the patches (mesh refinement)
    fnpf_6DOF_grid g0;
    vector<fnpf_6DOF_grid> gp;
    fnpf_amr *amr;
    int amr_layout;
};

#endif
