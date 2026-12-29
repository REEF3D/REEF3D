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
// REEF3D::CFD soil stress model (S 200): wave-induced response of a poro-elastic seabed, after the
// seabed model of Titi Sui (Hohai University). Biot's consolidation equations (u-p form) in the
// cells below the sediment bed (topo < 0, outside solids), one-way coupled to the CFD: the dynamic
// fluid pressure at the bed (CFD pressure minus its value at the start time S 213) is the pore pressure
// at the seabed surface and the load on the soil skeleton. The bed may move (S 10): the soil region
// follows it.
//
//   equilibrium   div sigma' - grad p = rho d2u/dt2               (S 200 2; S 200 1 quasi-static: 0)
//   storage       n beta dp/dt + d(div u)/dt = div(k/gamma_w grad p)
//
//   sigma' cross-anisotropic (z the axis of symmetry), Jeng (1997):
//     sxx = Ev (C11 exx + C12 eyy + C13 ezz), syy = Ev (C12 exx + C11 eyy + C13 ezz),
//     szz = Ev (C13 exx + C13 eyy + C33 ezz), txy = Ev G gxy, txz = Ev L gxz, tyz = Ev L gyz
//   beta = 1/Kw + (1-Sr)/Pw0; extension and tension positive, p the excess pore pressure
//
// Discretisation: the staggered grid of the CFD (displacements at the cell faces, p at the cell
// centres). The elastic operator is the gradient of the discrete strain energy (symmetric), the
// coupling term its exact transpose, variable-step BDF2 in time. Both equations are solved together in
// every step: the symmetric saddle-point system
//
//      | A + c0 rho M     -B^T          | |u|   |f|
//      | -B               -(S + T/a0)   | |p| = |g|
//
// with MINRES and a block-diagonal preconditioner: per rank the Cholesky factors of A + c0 rho M and of
// S + T/a0 + V/(Ev C33) (for B A^-1 B^T), block Jacobi over the ranks (S 220 1), or of the whole soil on
// rank 0 (S 220 2, the default on several ranks up to 1e6 2D soil cells); large 3D soils (S 220 0, from 3000 soil
// cells, 20000 on a narrow strip) a multigrid V-cycle per block, on any number of ranks (soil_stress_mg.h). The model has its own fields and a
// one-layer halo of its own (edges and corners included); nothing of the fluid solver is changed.
//
// Boundaries: bed surface (cell face to a fluid cell): p = p_b, sigma'.n = 0; in CFD the pore pressure
// condition at the bed level (the zero of topo above the centre of the top cell, at least a tenth of the cell
// from it) instead of the face, so that it moves continuously with the bed; solids (structures, e.g. a
// pipeline) and the bottom of the domain: u = 0, impermeable; lateral domain edges S 211 (1 roller:
// u.n = 0, no shear; 2 fixed: u = 0), impermeable.
//
// Soil region (every step, the bed may move): left out are bed cells with fluid on both sides in a direction
// (a cell of a staircase bed one cell wide or thick has no shear connection) and soil not connected through
// faces to a wall (it would float); their bed pressure is that of the fluid above. The reference of the bed
// pressure in cells that the bed uncovers later: the hydrostatic continuation of the fluid at the start.
// A cell that enters the soil starts with the pore pressure it had as a fluid cell and with the displacement
// of its faces that were there (no strain), so the cell itself enters without a jump; the traction-free face
// still moves by a cell (a smaller transient, decaying within the consolidation time of a cell).
//
// Soil box (S 219): bed cells outside the box are rigid below it (WALL) and rollers beside it.
// Preconditioner on several ranks (S 220): per rank (block Jacobi) or the whole soil on rank 0 (the
// iterations of one rank on any number of ranks).
// Residual pore pressure of cyclic loading (S 221 T Dr, Sumer et al. 2012, Seed and Rahman 1978):
//   S_r dp_r/dt - div(k/gamma_w grad p_r) = S_r f,   f = sigma'_0/(N_l T),   N_l = (tau/(alpha sigma'_0))^(1/beta)
//   S_r = 1/(Ev C33) + n beta, tau the amplitude of the vertical shear stress over the last period,
//   sigma'_0 = (1+2 K0)/3 gamma' d, alpha = 0.34 Dr + 0.084, beta = 0.37 Dr - 0.46; p_r = 0 at the bed,
//   p_r <= sigma'_0 (liquefied). The pore pressure of the soil for other models and the liquefaction
//   potential: p_e + p_r.
// Critical Shields number of the bed (S 218, Exner S 10 1 with CFD and NHFLOW): the seepage gradient
// i = (p_2 - p_1)/(gamma_w dz) between the two top soil cells of a column (one cell: to the bed pressure over
// half the cell), theta_c' = theta_c (1 - i/i_c), i_c = (s-1)(1-n) (Cheng and Chiew 1999), at least 0.05;
// S 218 1: upward seepage only (factor <= 1), 2 both.
// Checkpoints (P 48, I 45): the state of the soil on any decomposition.
// Bed pressure filter (S 226 tau): pf += (p_b - pf) dt/(tau + dt) per fluid cell, for the pressure transients of
// one or two steps of the CFD where the bed moves through a cell.
// Guards: the inputs are checked at the start (check_input); a solve that is not finite keeps the state of the
// step before (three in a row stop the run), bed pressures that are not finite are set to 0, a failed Cholesky
// factorisation falls back to the diagonal, MINRES without convergence warns; each with a message. MINRES
// starts from the linear extrapolation of the two levels before. REEF3D_*_Soil/*-Soil-Solver.log: one line
// per soil step (cells, iterations, residual, time).
// NHFLOW (S 225 H n): the soil is a layer of n cells of its own below the bed (the NHFLOW grid ends at
// the bed): the horizontal cells of NHFLOW, uniform in the depth below the bed (mild bed slopes: no
// metric terms), the bed pressure the hydrostatic plus the non-hydrostatic pressure of NHFLOW at the bed.
// The solids of NHFLOW (A 580 1, A 581-590) go on into the soil layer as deep as their geometry (monopile,
// caisson, buried cable): rigid and impermeable; a solid that ends at the bed lies on it as an impermeable lid.
// Structures (the solids in contact with the soil, numbered from the inflow; soil_stress_structure.cpp):
// REEF3D_*_Soil/*-Soil-Structure.dat, one line per soil step (with S 215 or S 216): the liquefaction potential of
// the soil cells at the structure, the force of the soil on it (excess and residual pore pressure, effective
// stress) and, for a structure completely in the soil (cable, pipeline), the density below which the pore
// pressure lifts it: rho_float = rho_w + Fz/(g V), in liquefied soil (S 221) with the whole weight of the grains in
// the water (the saturated density of the soil), not only up to sigma'_0 where p_r stops. The columns of soil below a structure have no bed of their
// own: sigma'_0 and the liquefaction potential there with the bed level around the structure.

#ifndef SOIL_STRESS_H_
#define SOIL_STRESS_H_

#include<vector>
#include<fstream>
#include<string>
#include<mpi.h>

class lexer;
class fdm;
class fdm_nhf;
class ghostcell;
class reefckpt;
class sediment_fdm;
class nhflow_geometry;

class soil_stress
{
public:
    soil_stress(lexer*, fdm*, ghostcell*);
    soil_stress(lexer*, fdm_nhf*, ghostcell*, nhflow_geometry*);
    virtual ~soil_stress();

    // at the new time level of a CFD or NHFLOW step (after simtime += dt)
    void step(lexer*, fdm*, ghostcell*);
    void step(lexer*, fdm_nhf*, ghostcell*);

    // checkpoints (driver_ckpt.cpp)
    void ckpt_write(reefckpt&);
    bool ckpt_read(reefckpt&);

    // the critical Shields number of the bed from the seepage (S 218), after bedshear::taucritbed
    void critical_shields(lexer*, sediment_fdm*);

    // for other models (CPM Q 69 2): the model of the run (nullptr without S 200), whether it has started
    // (S 213), the pore pressure of a cell of the rank (excess and residual; 0 outside the soil)
    static soil_stress *instance;
    bool running() const {return active;}
    double pore(int i, int j, int k) const
    {
        const int q = id(i,j,k);
        return int(ctype[q])==SOIL ? X[3*N+q] + (residual ? pr[q] : 0.0) : 0.0;
    }

    enum celltype : int {NOCELL=0, SOIL=1, FREE=2, WALL=3, ROLLER=4};
    enum dofkind : int {NODOF=0, UNK=1, ZERO=2};

private:
    // a vector of the system: ux, uy, uz at the faces, p at the cell centres (4 blocks of N);
    // tc >= 0: the unit vector of the unknown tc (block), tq (index), for the diagonal
    struct vget
    {
        const double *x;
        int tc, tq;
    };

    // set-up (soil_stress.cpp)
    void setup(lexer*, ghostcell*);
    void check_input(lexer*, ghostcell*);
    bool finite_state(ghostcell*, const std::vector<double>&, int) const;
    void step_all(lexer*, ghostcell*);
    void ini(lexer*, ghostcell*);
    void classify(lexer*, ghostcell*);
    void enter(const std::vector<double>&, const std::vector<double>*);
    void bed_pressure(lexer*, ghostcell*);
    void open_probes(lexer*);
    void halo(ghostcell*, double*);
    void halo_all(ghostcell*, std::vector<double>&);
    bool inbox(int,int,int) const;

    // solver (soil_stress_solve.cpp)
    void solve(lexer*, ghostcell*);
    void rhs(std::vector<double>&) const;
    void apply(ghostcell*, std::vector<double>&, std::vector<double>&);
    void precon(const std::vector<double>&, std::vector<double>&) const;
    double dot(ghostcell*, const std::vector<double>&, const std::vector<double>&) const;
    void diagonal();
    void factorize(ghostcell*);
    void multigrid_setup(bool, bool);
    double mech_row(int, int,int,int, const vget&) const;
    double flow_row(int,int,int, const vget&) const;
    double flow_trans(int,int,int, int&, bool pc=false) const;
    double strain_vol(int,int,int, const vget&) const;
    void normal_stress(int,int,int, const vget&, double&, double&, double&) const;
    double edge_xz(int,int,int, const vget&, double&, double&) const;
    double edge_yz(int,int,int, const vget&, double&, double&) const;
    double edge_xy(int,int,int, const vget&, double&, double&) const;
    double face_mass(int, int,int,int) const;

    // the bed of the columns, residual pore pressure, critical Shields number (soil_stress_bed.cpp)
    void columns(lexer*, ghostcell*);
    double shear_vertical(int,int,int) const;
    void residual_step(lexer*, ghostcell*);
    void columns_covered(lexer*, ghostcell*);

    // structures in the soil (soil_stress_structure.cpp)
    void embedded(lexer*);
    void structure_number(lexer*, ghostcell*);
    void structure_print(lexer*, ghostcell*);

    // output (soil_stress_print.cpp)
    void postprocess(lexer*, ghostcell*);
    void print_vtu(lexer*);
    void print_probes(lexer*, ghostcell*);

    // the arrays have a halo of one cell: i = -1 .. knox, j = -1 .. knoy, k = -1 .. knoz
    inline int id(int i, int j, int k) const {return ((i+1)*NY + (j+1))*NZ + (k+1);}
    inline int type(int i, int j, int k) const {return int(ctype[id(i,j,k)]);}
    inline double U(const vget &g, int c, int i, int j, int k) const
    {
        const int q = id(i,j,k);
        if(int(kind[c][q])!=UNK)
        return 0.0;
        if(g.tc>=0)
        return (g.tc==c && g.tq==q) ? 1.0 : 0.0;
        return g.x[c*N+q];
    }
    inline double P(const vget &g, int i, int j, int k) const
    {
        const int q = id(i,j,k);
        if(int(ctype[q])!=SOIL)
        return 0.0;
        if(g.tc>=0)
        return (g.tc==3 && g.tq==q) ? 1.0 : 0.0;
        return g.x[3*N+q];
    }
    double DXN(int) const;
    double DYN(int) const;
    double DZN(int) const;
    double DXP(int) const;
    double DYP(int) const;
    double DZP(int) const;
    // vertical node k and cell centre k of column (i,j) (NHFLOW: below its bed)
    double ZN(int,int,int) const;
    double ZP(int,int,int) const;
    inline int col(int i, int j) const {return i*knoy + j;}

    lexer *p;
    fdm *a = nullptr;           // CFD
    fdm_nhf *d = nullptr;       // NHFLOW
    bool layer = false;         // NHFLOW: the soil layer of its own below the bed (S 225)
    int knox,knoy,knoz,NY,NZ,N;
    int nbzm,nbzp,perz;         // the neighbours in z (NHFLOW: none)
    std::vector<double> zn;     // NHFLOW: the nodes in z, relative to the bed, k = -2 .. knoz+2 at k+2
    std::vector<double> zbed;   // NHFLOW: the bed level of the columns
    nhflow_geometry *geom = nullptr;    // NHFLOW: the solids
    std::vector<int> embed;     // NHFLOW: the solid that holds the cell, 0 for none
    std::vector<double> zembed; // NHFLOW: the bed level of embed

    // structures: the number of the structure of a cell (0 none; with halo), the structures in contact with the
    // soil at the start (the columns of the file); -1: not numbered yet
    std::vector<double> struc;
    int nstruc = -1;
    std::vector<int> slist;
    std::ofstream strucfile;
    bool dim3;
    bool active=false;
    int model;
    MPI_Comm comm;
    std::string outdir, outname;

    // material
    double Ev,C11,C12,C13,C33,Gh,Gv,Kx,Ky,Kz,rho,rhof,grav,gsub,K0,patm;

    // state
    std::vector<double> ctype;              // cell type (celltype)
    std::vector<double> kind[3];            // dof kind of the faces i+1/2, j+1/2, k+1/2 (dofkind)
    std::vector<double> X, Xn, Xnn;         // ux, uy, uz, p now, at n and n-1
    std::vector<double> pb;                 // pore pressure at the bed: at the fluid cells
    std::vector<double> pbf, pbv;           // S 226: the filtered bed pressure, 1 where it is set
    std::vector<double> pref;               // fluid pressure at the start time
    std::vector<double> stor;               // storage n beta of the cells
    std::vector<double> hbed;               // top soil cells: distance of the centre to the bed (classify)
    std::vector<double> D;                  // diagonal (fallback preconditioner)
    struct factor;                          // the block preconditioner: Cholesky of A and of S + T/a0 + beta (Eigen)
    factor *fac = nullptr;
    std::vector<int> own[4];                // owned unknowns: faces and soil cells of the rank

    // a restart (ckpt_read): the region and the a0, c0 of the factors at the checkpoint, so that the
    // preconditioner is the one of the run that wrote it
    bool ck_fac = false;
    std::vector<double> ck_ctype;
    double ck_a0f = 0.0, ck_c0f = 0.0;
    void arrays(std::vector<std::pair<std::string,double*> >&);
    void factor_state(double&, double&, bool&, std::vector<double>&) const;

    // residual pore pressure (S 221)
    bool residual = false;
    std::vector<double> pr;                 // residual pore pressure
    std::vector<double> tauwin, tauamp;     // largest vertical shear stress in the period running, of the last one
    double win_t0 = 0.0;
    int pr_iter = 0;

    // the columns (columns()): top of the soil, bed pressure and pore pressure of the top cell, critical
    // Shields factor
    std::vector<double> ctop, cpb, cpt, cdz, cp2, cdz2, bedfac;

    // MINRES vectors
    std::vector<double> b, r1, r2, y, v, w, w1, w2;

    // time
    double t_last, dt, dt_old;
    double a0,a1,a2;    // BDF2 first derivative
    double c0,c1,c2;    // second derivative (S 200 2)
    int nsteps, nsolve;

    // statistics
    int iter, iter_max, soilcells;
    double resid, soiltime;

    // guards: failed solves in a row, solves that did not converge, bed pressures that were not finite,
    // failed factorisations, the probes outside the soil reported
    int nfail = 0, nnoconv = 0, nbadbed = 0, nbadfac = 0;
    bool probes_checked = false;
    bool global_limited = false;            // S 220 0: the whole soil too large for rank 0, per rank instead
    bool multigrid = false;                 // S 220 0: large 3D soils, the multigrid preconditioner
    std::ofstream logfile;                  // REEF3D_*_Soil/REEF3D-*-Soil-Solver.log: one line per soil step
    int n_in = 0, n_out = 0;                // cells that entered and left the soil in the step
    double pbmin = 0.0, pbmax = 0.0;        // the range of the bed pressure over the top soil faces

    // output
    std::vector<double> post;               // cell outputs (postprocess)
    static constexpr int npost = 17;
    double printtime;
    int printcount;
    std::ofstream probefile;
    MPI_Comm colcomm;                       // the ranks of a column (liquefaction potential)
};

#endif
