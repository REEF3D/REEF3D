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

#ifndef IDIFF2_FS_DEVICE_H_
#define IDIFF2_FS_DEVICE_H_

#include<string>
#include"diffusion.h"
#include"increment.h"
#include"cfd_device.h"
#include<vector>

struct cfd_wall_list;
class idiff2_FS;
struct cfd_host_par;

using namespace std;

// The implicit diffusion of the momentum (D 20 2 in 3D, idiff2_FS) on a device (N 60 1 Metal, 2 and 3
// the reference device): the system of idiff2_FS for one velocity component,
//
//     (1/(alpha dt) + L) x = cross terms + x0/(alpha dt),
//
// solved with Jacobi sweeps (kernel cfk_djac) in place of the BiCGStab of the host. The diagonal of the
// system is 1/(alpha dt) plus the sum of the others, and with the viscosities and time steps of a wave
// simulation the others are small against it: the host solver needs one iteration, a sweep takes the
// residual down by their share of the diagonal. The stopping criterion is that of the host solver (N 43,
// the norm of the residual over the number of cells). No matrix is stored: a sweep works out the
// coefficients in the cell.
//
// The velocities and the viscosities go to the device once per step, the component goes out and comes
// back once; between two sweeps the cells next to ghost cells come back, the host sets the ghost cells
// (ghostcell::start1, 2, 3: the exchange between the ranks, periodic copies) and they go out.
//
// The result differs from that of the host solver within the tolerance N 43 (another solver); with N 43
// at round-off the two agree to round-off (Regression, *_diff_n60_3).
//
// apply_u, v, w (the explicit part of D 23 2 at the end of a step) run the same kernel with dapp 1.
//
// D 22 2 (no-slip walls): the walls of the domain act through their ghost cells, which are set between the sweeps, the
// solids and the bed as in diff_forced: the kernel has their level set at the velocity nodes (aPHI, first 1).
//
// Everything else is idiff2_FS (held here): the scalars, and, with the reason printed by
// use(), the wall law (B 10) with D 22 2 beside solids or a bed, D 24 > 0, a porous medium, the mesh refinement; a system that the sweeps do
// not solve in SWEEPMAX sweeps goes to the solver of the host.
class godunov_device;

class idiff2_FS_device final : public diffusion, public increment
{
public:
	idiff2_FS_device(lexer*);
	virtual ~idiff2_FS_device();

	void diff_scalar(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, double, double) override final;
	void diff_scalar(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, double, double) override final;
    void idiff_scalar(lexer*, fdm*, ghostcell*, solver*, field&, field&, double, double) override final;

    void diff_u(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, field&, double) override final;
	void diff_v(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, field&, double) override final;
	void diff_w(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, field&, double) override final;

    bool apply_available() override final {return true;}
    void apply_u(lexer*, fdm*, ghostcell*, field&, field&, field&, field&) override final;
    void apply_v(lexer*, fdm*, ghostcell*, field&, field&, field&, field&) override final;
    void apply_w(lexer*, fdm*, ghostcell*, field&, field&, field&, field&) override final;

    // apply for component c with the result left on the device for the predictor of the next step (one-step scheme on
    // one rank): D, whose cells of the loop are 0, stands for weight times it. predict() with this D takes it from
    // the device; explicit_flush() brings it to the fields for anything else that reads them (the host as predictor, a
    // checkpoint). false: nothing done. REEF3D_CFD_DEVICE_DHOLD=0: off
    bool apply_hold(lexer*, fdm*, ghostcell*, int c, field &D, double weight, field&, field&, field&);
    static void explicit_flush();
    bool explicit_held(int c) const {return dheld[c]!=nullptr;}

    // Velocities flush() brought to the host with their ghost cells are on the device still, until the next solve:
    // for the kernels of the same step that read them (level set, explicit diffusion), at from the start of the
    // device r of the rank. The ghost cells no kernel sets are sent. mirror_end(): the host changed them
    static bool mirror(lexer*, const double *u, const double *v, const double *w, cfd_device *r, long at[3], int step=-1);
    static void mirror_end() {mholder = nullptr;}

    // The same velocities at the start of the next step (N 40 5), where nothing has changed them on the host but the
    // relaxation zones, and these did it on the device as well (ioflow::vel_relax_start_device). mirror_start: the host
    // has copied a->u, a->v, a->w to us, vs, ws; mirror_take: once per step, before the first solve, at as above
    static void mirror_start(lexer*, const double *u, const double *v, const double *w, const double *us, const double *vs, const double *ws);
    static bool mirror_take(lexer*, const double *us, const double *vs, const double *ws, cfd_device *r, long at[3]);

    // N 60 asks for the device and the run is one the kernel covers; if not, the reason once on rank 0
    static bool use(lexer*);

private:
    enum {SWEEPMAX=30};

    bool solve(lexer*, fdm*, ghostcell*, int c, field &diff, field &u, field &v, field &w, double alpha);
    bool apply(lexer*, fdm*, ghostcell*, int c, field &D, field &u, field &v, field &w);

public:
    // the predictor of the momentum of the one-step scheme on the device, from the convection the
    // Godunov kernels kept there: x0 = u(n) + dt (F + C) [+ dt D] (cfk_mpred), the first iterate of
    // the next solve of component c, which then sends no x0. F the terms of the host (sources,
    // pressure gradient, gravity), D the explicit diffusion of the step before or nullptr. false:
    // nothing done, the host makes the predictor as before
    bool predict(lexer*, fdm*, ghostcell*, int c, godunov_device *g, field &F, field *D, double dt, bool walls=false);

    // F and D of the predictor of component c sent ahead, before the Godunov kernels of the component
    // are launched: predict() then sends nothing, and the kernels of the convection and the predictor
    // are one queue with one wait (sending waits for what is in the queue). F and D must be those
    // predict() gets
    // out: the field of the host the solution belongs to (held on the device: the ghost cells no wall sets go out)
    void predict_send(lexer*, fdm*, ghostcell*, int c, field *F, field *D, field &out);

    // The ghost cells of held velocities by a kernel (cfd_ghost_device.h), on one rank: no cells go back and forth
    // between the sweeps, for the projection and after it, and the sweeps queue without a wait in between.
    // The host then has nothing of a held velocity until flush(), which brings the ghost cells too.
    // REEF3D_CFD_DEVICE_GHOST=0: the ghost cells of the host
    bool device_ghosts() const {return hoff[0]>=0 && hoff[1]>=0 && hoff[2]>=0 && hgc[0] && hgc[1] && hgc[2];}

    // The wall law of the momentum in the predictor (cfk_gwall): the faces of component c, made by the caller for
    // the state walls_key; predict() applies them, and F of the host is not sent (nullptr in predict_send)
    // the state walls_key: the loops and the faces the list was made from
    long walls_key(lexer*, int c);
    bool walls_known(int c, long key) const {return wkey[c]==key;}
    bool walls_ok(int c) const {return wok[c];}
    bool walls_set(int c, long key, cfd_wall_list &L);
    void walls_none(int c, long key) {wkey[c] = key; wok[c] = false;}
    // the faces of a floating body, for the next predict() of the component; false: no room
    bool walls_body(int c, cfd_wall_list &L);
    bool holding_on() const {return holdon;}

    // The pressure gradient of component c in the predictor of the device: the pressure and the
    // densities of the faces (pressure::pgrad_arrays) go out once per step, with component 0. true:
    // the kernel of predict() takes the gradient off and F of the host must be without it; if
    // predict() then returns false the host adds the gradient itself. Not when a cell of the loop of
    // the component is none of the level set loop (its face density is not in the arrays).
    // REEF3D_CFD_DEVICE_PGRAD=0: the gradient of the host
    // The velocities stay on the device from the diffusion to the projection (one rank, the projection on
    // the device, nothing forces: momentum_rk::amr_momentum). While hold is on, a solve leaves its solution on
    // the device: the host gets it in the cells next to ghost cells only (what its ghost cell routines read)
    // and sets the ghost cells; everywhere else its field is not current. With the three solutions held,
    // the projection (pjm_corr_device) sends the ghost cells of the host (held_ghost) and works on the arrays
    // (held_at: from the start of the device of the rank); they stay held, corrected, for the relaxation zones
    // (ioflow::vel_relax_device), and momentum_rk::amr_project_after brings them to the host.
    // flush() brings what is held to the host and ends it; flush_held() does so for whoever holds.
    void hold(bool on) {holdon = on;}
    bool held(const double *u, const double *v, const double *w) const
    {return hoff[0]>=0 && hoff[1]>=0 && hoff[2]>=0 && hfld[0]==u && hfld[1]==v && hfld[2]==w;}
    bool holds(int c, const double *f) const {return hoff[c]>=0 && hfld[c]==f;}
    cfd_device* held_root() const {return dev!=nullptr ? dev->root() : nullptr;}
    long held_at(int c) const {return dev->view_base() + hoff[c];}
    long mask_gen() const {return maskgen;}   // counts the changes of the loops (their cells, lists and bytes)
    // The direct forcing of solids and a bed that do not move, on the held velocities (cfk_force): u -= w u in the
    // cells l of the three components (solid_forcing_cells, gen the state of the lists), and their ghost
    // cells again. The largest force goes to p->fbmax (and a->maxF, G, H in the first steps) with flush().
    // false: nothing done (the ghost cells are those of the host, or there is no room)
    bool force(lexer*, fdm*, const std::vector<int>* const l[3], const double* const w[3], long gen);
    // ... of a body that moves: u += w (ub - u) in the cells l, w and ub in the order of the list
    bool force_body(lexer*, fdm*, const std::vector<int>* const l[3], const std::vector<double>* const w[3], const std::vector<double>* const ub[3]);
    // the held velocities in the cells l to their fields
    void held_list(const std::vector<int> &l, field&, field&, field&);
    void held_ghost(lexer*, int c);
    // for work on the held velocities after the projection (cfd_singlephase_device), with device_ghosts(): the ghost
    // cells as the host has them after a projection (gcv 10, 11, 12); is a cell one flush() brings to the host; the cells
    // l of component c from the field of the host (put) or to it
    void held_ghost_end(lexer *p, int c) {ghost_launch(p,c,0,hoff[c]);}
    bool back_has(int c, long q) const {return back[c][size_t(q)]!=0;}
    void held_cells(int c, const std::vector<int> &l, bool put);
    void held_read(int c);
    void held_done();
    bool flush();      // true: with the ghost cells (gcv 10, 11, 12)
    static void flush_held();
    // who holds exactly these three fields, nullptr: nobody
    static idiff2_FS_device* holding(const double *u, const double *v, const double *w)
    {return (holder!=nullptr && holder->held(u,v,w)) ? holder : nullptr;}

    // The acceleration that is the same in every cell (gravity and W 29) is left out of F of component c:
    // the next predict() of c adds it in the kernel. If predict() returns false the caller adds it.
    void gravity(int c, double g) {gacc[c] = g;}

    // phi: the level set of those face densities instead of the three arrays (rx, ry, rz not read): the kernel
    // works the density of a face out as density_f::roface does, and the host makes no face densities
    bool pgrad_send(lexer*, fdm*, ghostcell*, int c, const double *press, const double *rx, const double *ry, const double *rz,
                    const double *phi=nullptr);

    // the Godunov convection of the momentum, if it is on the device: the sweeps read the velocities
    // of the cross terms where it holds them for the step (godunov_device::velocities, the device of
    // the rank) and the solve sends only the viscosities. REEF3D_CFD_DEVICE_VELSHARE=0: its own copy
    void partner(godunov_device *g) {gpart = g;}
private:
    godunov_device *gpart = nullptr;
    long velown = -1;       // the step whose velocities are in the arrays of this scheme
    bool velshare = true;
    void refresh(lexer*, fdm*, int c);
    void build(lexer*, fdm*, ghostcell*);
    void masks(lexer*, fdm*, int c);

    idiff2_FS *cpu = nullptr;
    cfd_device *dev = nullptr;
    bool failed = false;
    long ncell = 0;

    long oX0=0, oXA[3]={0,0,0}, oXB[3]={0,0,0}, oU=0, oV=0, oW=0, oVI=0, oED=0, oOUT=0;   // the iterates: a pair per component
    long oDN[3]={}, oDP[3]={};

    // per component: the cells of the loop with their cut faces (the byte of the kernel), the cells that
    // go back and forth, the flags the two were made from
    std::vector<unsigned char> mask[3], in[3];
    std::vector<int> sfl[3], sdf[3];      // the flags the byte was made from: made again when they change
    std::vector<int> pull[3], push[3];

    // the direct-forcing faces of a floating body: a copy of the lists, the count of their changes; D 22 2 with the wall
    // law: the cells with a face cut by it, the state of the lists they were found for
    std::vector<int> sgcdf[3], wlcell[3];
    long dfgen[3] = {0,0,0}, wlgen[3] = {-1,-1,-1};
    long faces_gen(lexer*, int c);
    void wall_faces(lexer*, int c);

    // D 22 2: the level set of the solids and the bed at the velocity nodes (diff_forced), what it was made from
    bool wphi = false;
    long oWP[3] = {0,0,0};
    std::vector<double> ssol, stop;
    long solgen = 0, solof[3] = {-1,-1,-1};
    std::vector<double> keep;

    long sentcount = -1;
    long fresh[3] = {-1,-1,-1};     // the step in which pgrad_send has compared the flags of the component, until its solve

    // predict(): the arrays of F and D, and the components whose x0 is on the device
    long oFH = 0, oDD[3] = {0,0,0};
    bool x0dev[3] = {false,false,false};
    bool fsent[3] = {false,false,false};    // predict_send: F and D of the component are on the device
    // pgrad_send: the arrays of the pressure and the three face densities, the step they hold, the
    // components whose gradient the kernel makes, and whether every cell of the loop of a component
    // has its face density in the arrays (with the flags of the level set loop it was found for)
    long oPR = 0, oRF[3] = {0,0,0};
    long oPH = 0, lPH = 0, oSP[3] = {0,0,0};        // the level set of the face densities, the sums of the spacings
    bool pgls = false;                     // the face densities from the level set in the kernel
    long pgcount = -1;
    long maskgen = 0;
    bool holdon = false;
    long hoff[3] = {-1,-1,-1};             // the held solution of a component in the block of this scheme, -1: none
    double *hfld[3] = {nullptr,nullptr,nullptr};   // the field of the host it belongs to
    inline static idiff2_FS_device *holder = nullptr;
    bool pgdev[3] = {false,false,false};
    double gacc[3] = {0.0,0.0,0.0};        // the constant acceleration the predictor kernel adds to F (gravity())
    bool pgon = true;
    int allhas[3] = {-1,-1,-1};
    std::vector<int> sf4;
    long flgen[3] = {-1,-1,-1}, fl4gen = -1;    // cfd_flags_same
    void viscosities(lexer*, fdm*);
    long lVI = 0, lED = 0;                      // the viscosities the kernels read: oVI, oED or those of another scheme
    double ppred = 0.0, rpred = 0.0;
    long npred = 0;

    // the explicit evaluation (apply): REEF3D_CFD_DEVICE_APPLY=0 leaves it to idiff2_FS
    bool applyon = true, appsent = false;
    double aput = 0.0, arun = 0.0, aget = 0.0, await = 0.0;
    long asteps = 0;
    const double *sU = nullptr, *sV = nullptr, *sW = nullptr;

    // the ghost cells on the device: set 0 gcv 10, 11, 12, set 1 gcv 7, 8, 9 (the projection)
    struct ghost_place {long n=0, b=0, t=0;};
    ghost_place gm[2][3];
    long capg[3] = {0,0,0}, capw[3] = {0,0,0};     // the faces there is room for
    long cgen[3] = {0,0,0}, ggen[3] = {-1,-1,-1};  // counts the changes of the loop of a component, the one of the maps
    int gcount[3] = {-1,-1,-1};
    bool gok[3] = {false,false,false};
    long rsent[3] = {-1,-1,-1};                    // the step whose rest[] is on the device
    lexer *hp = nullptr;                           // of what is held
    ghostcell *hpgc = nullptr;
    field *hfp[3] = {nullptr,nullptr,nullptr};
    bool hgc[3] = {false,false,false};             // the ghost cells of the held component are those of the device
    std::vector<int> rest[3];                      // the ghost cells no map sets
    std::vector<unsigned char> back[3];            // the cells flush() brings: the loop and the ghost cells of the maps
    long oRS = 0;                                  // the sums of the residual by columns, PLAN slices
    enum {PLAN=4};
    int dplan[3] = {2,2,2};                        // the sweeps the system took the last time
    bool ghosts(lexer*, ghostcell*, int c);
    void ghost_launch(lexer*, int c, int set, long off);
    bool sweeps_queued(lexer*, ghostcell*, int c, cfd_device *ldev, cfd_host_par &H, long db, long &oi, int &sweeps, std::string &err, bool &devfail);

    // the direct forcing: n the cells, b their numbers in the bytes, t the weights and, capf after them, w u
    ghost_place fm[3];
    long capf[3] = {0,0,0}, fgen = -1, nbyte = 0;
    fdm *fforced = nullptr;                        // the largest force of the held velocities is still on the device
    void force_max();
    void force_run(lexer*, fdm*, bool body);

    // the wall law
    ghost_place wm[3];
    std::vector<long> wpass[3];
    long wkey[3] = {-1,-1,-1};
    bool wok[3] = {false,false,false};
    // those of a floating body: two places each, one after the other, as the kernels of the step before may still have the other
    ghost_place wb[3][2];
    std::vector<long> bpass[3];
    long capb[3] = {0,0,0};
    int wbat[3] = {0,0,0};
    field *dheld[3] = {nullptr,nullptr,nullptr};   // the explicit part of a component on the device, its field
    double dweight[3] = {1.0,1.0,1.0};
    long dgen[3] = {-1,-1,-1};
    bool dkeep = false;
    inline static idiff2_FS_device *mholder = nullptr;
    bool mrest = false;
    long moff[3] = {-1,-1,-1}, mcount = -1;
    double *mfld[3] = {nullptr,nullptr,nullptr};
    inline static const double *sfld[3] = {nullptr,nullptr,nullptr};   // the copies of mirror_start, and its step
    inline static long scount = -1;
    inline static idiff2_FS_device *dholder = nullptr;
    bool fzero = false;                            // the array of F holds zeros

    cfd_device_clock clock;
};

#endif
