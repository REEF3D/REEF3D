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

#ifndef LEXER_H_
#define LEXER_H_

#include "control.h"
#include "coordinates.h"
#include "grid.h"
#include "increment.h"
#include "interpolation.h"
#include "looping.h"
#include "position.h"
#include "resize.h"
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <math.h>
#include <vector>

class weno_nug_func;
class ghostcell;
class geo_mesh;

using namespace std;

class runlog;

class lexer : virtual public resize_class, public grid, public control, public position, public interpolation, public coordinates
{
public:
    lexer();
    // SFLOW AMR patch: control keys copied from b, the patch geometry is set by sflow_amr
    lexer(const lexer &b, int);

    // the grids of a mesh refinement (lexer_amr.cpp): the runtime state of level 0 at the
    // construction, the members level 0 changes during the run before every step of a grid
    void amr_inherit(const lexer &b);
    void amr_follow(const lexer &b);
    std::vector<double> amr_last;  // amr_follow: the values it set (the contract check)
    int amr_own_io = 0;            // a block with open faces (G 54): the IO members of the RUN group are its own (lexer_amr.cpp)
    int amr_block = 0;             // multi-block grid: the block 1.. of DIVEMesh of a block's level-0 lexer (G 55: of its piece), 0 the native grid (its edge zones, B 522)
    virtual ~lexer();

    //-----functions------------------
    //---- setup
    void lexer_read(ghostcell *);
    void flagini();
    void gridfree_sflow();      // SFLOW: the boundary lists and sigma heights of the 3D grid, given back after the grid set-up
    void flagfree_fnpf();       // FNPF: the 3D flags only the grid set-up reads, given back after the initialisation
    void flagfree_nhflow_si();  // the semi-implicit NHFLOW: the 3D flags of the CFD velocities and solid forcing
    void gridini(ghostcell *);
    void grid_solids(ghostcell *);   // solids and topography of the grid file for all modules
    void geometry_ini(ghostcell *);  // horizontal geometry layer of the grid (lexer_geometry.cpp)
    void curv_report();              // checks of the CURV corridor grid of the geometry file
    void curv_nodes(ghostcell *);    // G 50: 2D nodes of the curvilinear grid
    void geometry_bed();             // G 50: cell bed levels from the curvilinear nodes
    vector<double> geo_zbn;          // G 50: bed level at the 2D nodes
    int curv_ni = 0, curv_nj = 0;    // G 50: the global nodes of the curvilinear grid
    vector<double> curv_gx, curv_gy, curv_gz;
    void curv_node(int K, int L, double &x, double &y, double &z) const;
    // G 50: the continuous logical coordinates (X, Y) of the physical point (x, y) in the global grid, in level-0
    // node units (cell K holds K <= X < K+1; the patches of level l subdivide them by 2^l); false: outside the
    // domain. The same on every rank (one table over the global nodes, built on the first call)
    struct curv_logical_cache *curvloc = nullptr;
    bool curv_logical(double x, double y, double &X, double &Y);
    void curv_logical_free();
    void gcd_ini(ghostcell *);
    void makeflag(int *);

    void read_grid();
    // a grid of this rank given in memory (the box grid of CPM on the mesh refinement, cfd_amr_cpm.cpp): read_grid
    // takes it instead of the files, and the grid has no geometry entities (its fields are set by its owner)
    std::vector<char> grid_mem;
    bool grid_inmem = false;
    void control_calc();
    void gridsize();
    void vecsize(ghostcell *);
    void vellast();
    void lexer_ini();

    // 2D
    void grid2Dsize();
    void flagini2D();
    void gridini2D();

    //-----data-----------------------

    // REEF3D

    int pointnum, cellnum, tpcellnum;
    int cellnum1, cellnum2, cellnum3;
    int pointnumtot, cellnumtot;
    int N4, N4_row, N4_col;
    int N7, N7_row, N7_col;
    int surf_tot;
    int *flag1, *flag2, *flag3, *flag4, *flag5, *flag7;
    int *flagsf1, *flagsf2, *flagsf3, *flagsf4;

    // flag
    double *flag_solid, *flag_topo;
    double *geobed;     // geodat bed level of the grid file (G 10)
    geo_mesh *gridgeo;  // solids and topography of the grid file (geometry core)
    double *data;
    double *topobed, *solidbed, *bed, *depth, *WL;
    int *wet, *wet_n;
    int *deep;
    int *wetfix = nullptr;    // mesh refinement (NHFLOW G 30): flag a cell keeps through wetdry, -1 none
    int amr_patch = 0;        // mesh refinement (CFD, G 15): 1 on the lexer of a patch
    int amr_cfd = 0;          // mesh refinement (CFD, G 1): 1 on level 0 while it runs: cfd_amr::velmax prints umax, vmax, wmax over the finest grids, not the time step
    double *amrvb = nullptr;  // mesh refinement (NHFLOW A 550): breaking viscosity of the source of a filled cell, -1 none
    int gcbextra;
    int solidread, toporead, porousread, topoforcing;
    int cms_flag;

    // GHOSTCELL
    int **gcb1, **gcb2, **gcb3, **gcb4, **gcb4a;
    int **gcin, **gcout, **gcpress;
    double *gcd1, *gcd2, *gcd3, *gcd4, *gcd4a;
    double **gcn;
    int gcextra1, gcextra2, gcextra3, gcextra4, gcextra4a, gcextra6;

    int gcdf1_count, gcdf2_count, gcdf3_count, gcdf4_count;
    // boundary-cell lists of the V-type ghost-cell sweeps (gc_startV.cpp), one per grid and
    // per type 1,2,3,4,7; gcbl_count: the step they were built for, -2: rebuild
    std::vector<int> gcbl_ijk[8];
    int gcbl_count[8];
    int **gcdf1, **gcdf2, **gcdf3, **gcdf4;
    int gcsldfeta4_count, gcsldfbed4_count;
    int **gcsldfeta4, **gcsldfbed4;

    int gcwall_count, gcin_count, gcout_count, gcpress_count, gcfsf_count, gcbed_count;
    int gcb1_count, gcb2_count, gcb3_count, gcb4_count, gcb4a_count;
    int gcpara_sum, gcparaco_sum;
    int gcb_fix, gcb_solid, gcb_topo, gcb_fb, solid_gcb_est, topo_gcb_est, solid_gcbextra_est, topo_gcbextra_est, tot_gcbextra_est;
    int gcb_sediment_est, gcb_floating_est;
    int bcside1, bcside2, bcside3, bcside4, bcside5, bcside6;

    // serial periodic BC
    int periodic1, periodic2, periodic3;
    int periodicX1, periodicX2, periodicX3, periodicX4, periodicX5, periodicX6;

    int **dgc1, **dgc2, **dgc3, **dgc4;
    int dgc1_count, dgc2_count, dgc3_count, dgc4_count;

    // PARALLEL
    int **gcpara1;
    int **gcpara2;
    int **gcpara3;
    int **gcpara4;
    int **gcpara5;
    int **gcpara6;

    int **gcparaco1;
    int **gcparaco2;
    int **gcparaco3;
    int **gcparaco4;
    int **gcparaco5;
    int **gcparaco6;

    int ***gcx7;
    int *gcx7_count;
    int ***gcxco7;
    int *gcxco7_count;

    int gcpara1_count, gcpara2_count, gcpara3_count, gcpara4_count, gcpara5_count, gcpara6_count;
    int gcparaco1_count, gcparaco2_count, gcparaco3_count, gcparaco4_count, gcparaco5_count, gcparaco6_count;
    int gcslpara1_count, gcslpara2_count, gcslpara3_count, gcslpara4_count;
    int gcslparaco1_count, gcslparaco2_count, gcslparaco3_count, gcslparaco4_count;
    int nb1, nb2, nb3, nb4, nb5, nb6;
    int mx, my, mz;
    int mpi_edgenum, mpi_nodes, mpi_size;
    int *mpi_index, *mpi_edges;

    int ulast, vlast, wlast, flast, ulastsflow;
    int velcorr;
    int stencil;

    // Solver
    int *range_col4, *range_row4, *range_col7, *range_row7;
    int *sizeM1, *sizeM2, *sizeM3, *sizeM4, *sizeM4a, *sizeM6, *sizeM9;
    int *sizeS1, *sizeS2, *sizeS4;
    int mglevel_max, *MGL;

    // SMO
    int veclength;
    int M_size, M_2D_size;

    // SLICE
    int *flagslice1, *flagslice2, *flagslice4;

    int slicenum, vec2Dlength;

    int pointnum2D, cellnum2D, cellnumtot2D, polygon_sum;

    // SLICE ghostcell
    int gcbsl1_count, gcbsl2_count, gcbsl3_count, gcbsl4_count, gcbsl4a_count;
    int gcslin_count, gcslout_count;
    int gcslawa1_count, gcslawa2_count;
    int **gcbsl1, **gcbsl2, **gcbsl3, **gcbsl4, **gcbsl4a;
    int **gcslin, **gcslout;
    int **gcslawa1, **gcslawa2;

    int **dgcsl1, **dgcsl2, **dgcsl3, **dgcsl4;
    int dgcsl1_count, dgcsl2_count, dgcsl3_count, dgcsl4_count;

    // SLICE parallel
    int **gcslpara1;
    int **gcslpara2;
    int **gcslpara3;
    int **gcslpara4;

    int **gcslparaco1;
    int **gcslparaco2;
    int **gcslparaco3;
    int **gcslparaco4;

    // flow parameters
    const double cmu;
    double deltax, sigT, Ui, Ua, Uo;
    double Ho, Hi;

    // 6DOF
    double ufb, vfb, wfb;
    double pfb, qfb, rfb;
    double ufbi, vfbi, wfbi;
    double pfbi, qfbi, rfbi;
    double xg, yg, zg;
    double xgn, ygn, zgn;
    double phi_fb, theta_fb, psi_fb;
    double ufbmax, vfbmax, wfbmax;
    int mooring_count, net_count;

    // FSI
    int FSI_count;

    // time + iterations
    int inneriter, count, solveriter, preconiter, count_statestart;
    int solver_status, solver_error;
    int sediter;
    double final_res;
    double dt, dt_old, simtime, viscmax, RK_alpha;
    double dt_crit;  // FNPF: the step of the time-step criterion at N 47 1 (fnpf_timestep), scales the theta-Robin relaxation zones
    double mindt, maxdt;
    double umax, vmax, wmax, epsmax, kinmax, pressmin, pressmax, omegamax;
    double presstime, veltime, reinitime, turbtime, plstime, itertime;
    double sedsimtime, sedwavetime;
    double wavecalctime;
    double meantime, totaltime;
    double gcmeantime, gctotaltime;
    double Xmeantime, Xtotaltime;
    double poissontotaltime = 0.0;  // CFD: the sum of poissontime (all projections of a step) over the run
    double maxbed, minbed;
    double susptime, maxtopovel;
    double gctime, xtime;
    double volume1, volume2, volume3;
    double tank_vol;
    double Qi, Qo;
    double dtsed, sedtime, slidecells;
    double bedmax, bedmin;
    double field4time;
    double printtime, sedprinttime, fsfprinttime, fsfsedprinttime, probeprinttime, stateprinttime, exportprinttime;
    double wavetime;
    int open_xm, open_xp, open_ym, open_yp;  // iowave Riemann / Flather edge on x- / x+ / y- / y+ (NHFLOW): ghost cells set by iowave
    int paddle_xm, paddle_xp;                // iowave piston paddle (B 98 9 / B 99 9, NHFLOW) at x- / x+: a moving wall, dp/dn = 0 there
    int river_xm = 1, river_xp = 1;          // NHFLOW B 60: the -i / +i walls are in- / outflow faces (0: walls; a block with one open face, G 54)

    // solver watch
    int uiter, viter, witer;
    int kiniter, epsiter;
    int poissoniter, laplaceiter;
    int lsmiter;
    int suspiter, topoiter;
    int heatiter, concentrationiter;
    int printcount, printcount_sixdof;
    double utime, vtime, wtime;
    double recontime, fsftime;
    double dftime;
    double kintime, epstime;
    double poissontime, laplacetime, matrixtime, ptime;
    double sftime, fbtime, fsitime;
    double fbdt, fbmax;
    double sfdt, sfmax;
    double lsmtime, heattime, concentrationtime;
    double printouttime;
    double phimean, phiout, phiin;
    double fsfin, fsfout;
    double fsfinval, fsfoutval;
    double pcnorm, ucnorm, vcnorm, wcnorm;
    double alpha;
    double pressgage;

    // wave coefficients
    double wT, wV, wH, wA, wL, wd, ww, wk, wC;
    double wHs, wAs, wwp, ww_s, ww_e, wTp, wLp;
    int wN;
    double wts, wte;

    // free surface
    double psi, psi0;
    double psi_rho;  // G 28: the half width of the smoothed interface of the fluid properties, the same on all levels of the mesh refinement; 0: F 45 times the local cell size (interface_width.h)
    int reini_iter;  // reinitialisation iterations of the next reini call (the momentum classes set it per stage, default F44)
    int pressval;

    // PARALELL
    int mpirank;

    // run log (REEF3D_Case/REEF3D_<SOLVER>_run.jsonl); writers call it after an output
    runlog *plog = nullptr;
    int gcx_1range1[7], gcx_3range1[7];
    int gcx_1range2[7], gcx_3range2[7];
    int gcx_1range3[7], gcx_3range3[7];
    int gcx_1range4[7], gcx_3range4[7];

    weno_nug_func *wenofunc;

    // sigma coordinate
    double *sig;
    double *sigx, *sigy, *sigz, *sigt;
    double *sigxx;
};

#endif
