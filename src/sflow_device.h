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

#ifndef SFLOW_DEVICE_H_
#define SFLOW_DEVICE_H_

#include"sflow_device_waves.h"
#include <string>
#include <functional>
#include <memory>
#include <vector>

#include<vector>
#include<array>
#include<functional>

class lexer;
class fdm2D;
class ghostcell;
class ioflow;
class sflow_subgrid;
struct sfl_launch;

//  SFLOW on a device (N 60): the explicit hydrostatic step with wetting
//  and drying in a closed basin, in single precision.
//
//  The device holds the whole state - level, discharges, velocities, wet
//  flags - in its own arrays and runs every stage of the step on them with
//  the kernels of sflow_device_kernels.h.  Between two outputs nothing comes
//  back to the host but four numbers per 64 cells for the time step, and
//  the cells along the open edges, from which the host sets their ghost
//  cells once per step: the fields of fdm2D are filled by pull() when an
//  output is due.
//
//    N 60 1  Metal - the GPU of an Apple Silicon Mac (sflow_device_metal.cpp,
//             in every macOS build)
//    N 60 2  reference - the same kernels in loops on the CPU, single
//             precision; for testing the device path on any machine
//    N 60 3  reference in double - the same scheme as the CPU path to
//             round-off; tells a difference of the scheme from one of the
//             precision
//
//  One rank, one Cartesian grid; edges closed or open (B 520 methods 3-6:
//  Riemann, Flather, clamped level, clamped discharge, with the tide
//  backgrounds B 510), Coriolis force.  The semi-implicit step (A 210 11,
//  12, 13; sflow_device_si.cpp), with A 210 12 and 13 also with the
//  non-hydrostatic pressure A 220 2 and 3 (sflow_device_nh.cpp), and with
//  dry land next to deep water as a wall (A 221 2).
//  unsupported() names what is not in yet.

//  arrays of the device, in one block of memory
enum sfl_array {SFA_ETA0=0, SFA_ETA1, SFA_ETA2,     // level of the three stage states ...
                SFA_EL0, SFA_EL1, SFA_EL2,          // ... and the round-off carried with it
                SFA_UH0, SFA_UH1, SFA_UH2, SFA_VH0, SFA_VH1, SFA_VH2,
                SFA_U, SFA_V,
                SFA_DEP,                            // still water depth
                SFA_KS2,                            // g n^2 (Manning), (1.16 u_rms)^2 of the waves at the bed; behind them the
                                                    // vegetation (A 239 1), 3 per cell
                                                    //     (A 750): 2 per cell
                SFA_FEX, SFA_FUX, SFA_FVX, SFA_FEY, SFA_FUY, SFA_FVY,
                SFA_KL,                             // factor of the positivity limiter
                SFA_FC,                             // Coriolis parameter (W 211), wind stress Tx, Ty and air pressure
                                                    //     gradient Gx, Gy (W 200, met_forcing): 5 per cell
                SFA_EDX, SFA_EDY,                   // state of the ghost cells of open edges, 5 numbers per cell of an edge
                SFA_CX, SFA_CY,                     // WENO coefficients of the faces, 36 arrays each
                SFA_RDX, SFA_RDY,                   // 1/dx, 1/dy of the cells
                SFA_RED,                            // results of sfl_reduce
                SFA_DWX, SFA_DWY,                   // still water depth of a wall face (the ghost faces of dfx, dfy: sflow_f::device_ini)
                SFA_MET,                            // curvilinear grid (G 50): SX1 SY1 LEN1 SX2 SY2 LEN2 AREA2D of the cells, 7 numbers each
                SFA_HSR,                            // REEF3D::HYDRO: 2 numbers per cell, 1 in the fluid, its sources without
                                                    //     the uniform rain (sflow_device_hydro.cpp)
                SFA_HYP,                            // ... its losses, 11 numbers per cell (sfl_hsink)
                SFA_HXC,                            // ... the cells that exchange water with the pipe network (R 120): 4 numbers
                                                    //     each, i, j, the change of their water [m], the factor of their momentum
                SFA_QOS, SFA_QOA,                   // the explicit step, in- and outflow (B 60): the faces of the outflow side
                                                    //     (7 numbers each, sfl_qout), their discharge over the step
                SFA_WET0, SFA_WET1, SFA_TMP,        // wet flags (stage, after wetdry), one byte per cell
                SFA_FL,                             // 1 a cell of the fluid, 0 a solid and the halo (bytes)
                SFA_MLD,                            // the bed to the next cell not steeper than 1:1: bit 1 in x, 2 in y (bytes)
                SFA_EWT,                            // 1 a cell at an edge with a given level above its bed (set_edgewet)
                SFA_N};

//  arrays of the semi-implicit step (A 210 11/12/13), after the ones above.  It also uses, of the arrays above: ETA0/1 and
//  EL0/1 in turn for the level, UH0, VH0, U, V, UH1 and VH1 for the predictor, UH2 and VH2 for its sources, FUX, FVX,
//  FUY, FVY for the advective fluxes, FEX and FEY for the face gradient of eta^n, KL for the friction factor of the
//  cells, ETA2 for the depth of the gravity term, EL2 for the last increment of the level.  After SIA_N: six arrays
//  per coarse level of the eta solve (couplings, reaction, diagonal, solution, right-hand side)
enum sfl_si_array {SIA_QX=SFA_N, SIA_QY,            // face discharges q^n
                   SIA_HXO, SIA_HYO, SIA_QXO, SIA_QYO, SIA_WLO,     // time levels: depth and discharge of the faces, depth,
                   SIA_QXD, SIA_QYD,                // ... rate of change of the discharge of the faces (sis_face_a)
                   SIA_KS,                          // roughness height (friction of the faces), the waves as SFA_KS2: 2 per cell
                   SIA_HX, SIA_HY, SIA_ALX, SIA_ALY, SIA_MFX, SIA_MFY, SIA_QXA, SIA_QYA, SIA_QXN, SIA_QYN,
                   SIA_CX0, SIA_CY0, SIA_QXE, SIA_QYE, SIA_AX, SIA_AY,
                   SIA_AXS, SIA_AYS, SIA_RR, SIA_DG, SIA_Z, SIA_R,  // eta solve, level 0
                   SIA_D, SIA_PP, SIA_AP,                           // increment of the level, direction, A p
                   SIA_UHA, SIA_VHA, SIA_UHB, SIA_VHB,              // stages of the SSP-RK predictors (A 210 12/13)
                   SIA_ACU, SIA_ACV, SIA_FWC, SIA_WLQ,              // acceleration of t^n, weight of fast flow, depth at t^{n+1}
                   SIA_THG,                         // theta of the gravity term
                   SIA_DPX, SIA_DPY,                // distance of the cell centres
                   SIA_SEX, SIA_SEY,                // the edges of the step, 14 numbers per cell of an edge
                   SIA_RED,                         // results of sis_reduce
                   SIA_PART1, SIA_PART2, SIA_ROW1, SIA_ROW2, SIA_SC,    // sums of the eta solve
                   SIA_HOC, SIA_BCA,                // cells of the fourth-order operators, wet cells of the predictor (bytes)
                   SIA_R1, SIA_RR1, SIA_BD,         // wetting and drying iteration (A 229): the rows of the all-wet pattern,
                   SIA_PW, SIA_PW0, SIA_RCH,        // the wet pattern, the one before, the marks of the island search
                   SIA_DWC,                         // A 221 2: the cells next to dry land that keep it as a wall (bytes)
                   SIA_GL,                          // the ghost cells of the solids inside the grid, 4 numbers per entry
                   SIA_GT,                          // ... as single copies (ghost cell, source cell, sign of U), 3 numbers each
                   SIA_GX,                          // ... the explicit step: ghost cell, source, cell at the solid, sign; 4 numbers each
                   SIA_GN,                          // ... curvilinear grid: the normal of the wall face, 2 numbers per entry of
                                                    //     SIA_GL, then per entry of SIA_GX
                   SIA_MBM,                         // multi-block grid: 1 a row of the eta system over all blocks, 0 a cell
                                                    //     around the grid or the ring (bytes)
                   SIA_MXE, SIA_MXTE, SIA_MXH, SIA_MXU, SIA_MXTU,   // the maxima of the run (P 112, P 115): level, its time,
                   SIA_MXD, SIA_MXDL, SIA_MXF, SIA_MXC,             // depth, speed, its time, flood duration (two numbers),
                                                                    // first flood time, class (sis_max)
                   SIA_MXW, SIA_MXPA,               // ... the largest wind and the lowest air pressure (W 200 on the device)
                   SIA_MST, SIA_MGG, SIA_MUV,       // W 200 on the device (sis_mcell, sis_mgrad): the stencil of a cell in the
                                                    //     records (a, ai, aj, aij, wx, wy), the geometry of the gradient
                                                    //     (curvilinear: xe ye xn yn det; else the two widths at 0 and 3),
                                                    //     u10, v10, pa of the cell
                   SIA_MR0, SIA_MR1,                // ... the two records of the file around the time (u10, v10, pa of the window)
                   SIA_XQD, SIA_XQS,                // multi-block grid, the step on the GPU alone: the cells of the copies into this
                                                    //     grid and the cells they copy in the source grids, as numbers
                   SIA_RU, SIA_RV, SIA_RW,          // ... the cell velocities and the wet flags of the native grid after the last
                                                    //     stage, kept for the host until the end of the step (mb_cells_keep)
                   SIA_OL,                          // the explicit step: the cells of the outflow sides with the level of F 50 2/3
                   SIA_OLV,                         // ... their level before it, two numbers each
                   SIA_NB,                          // weight of the numerical beach (B 99 1/2) of the cells, 1 outside
                   SIA_GEN,                         // the relaxation wave generation (B 98 2): 6 numbers per cell of its zone
                   SIA_WVF, SIA_WVS, SIA_Z0C,       // REEF3D::SEASTATE (A 750, sflow_device_seastate.cpp): 7 numbers per cell (wave
                                                    //     force x, y, div(M), roughness of the sea state, Stokes transport x, y,
                                                    //     velocity of the breaker turbulence), the mass source of the semi-implicit step, W 207 7: the table of the
                                                    //     Charnock roughness
                   SIA_WVJ,                         // ... the part of the vortex force (A 751 2) with the current of the stage and
                                                    //     the mixing by the breaking waves, as in SFA_FC, 2 numbers per cell
                   SIA_GWP, SIA_GWK, SIA_GWT,       // ... a first-order irregular wave (sis_gwave): cos, sin of the phases of
                                                    //     the cells per component, 7 numbers per component, cos, sin of
                                                    //     -w t - e of the step
                   SIA_SPS,                         // X 10 3: the level of the ship pressure of the step, -p/(rho g)
                   SIA_DCE, SIA_DCW, SIA_DCN, SIA_DCS, // A 212 2: the coefficients of the implicit diffusion of a component
                   SIA_DDG, SIA_DRH,                // ... its diagonal and right-hand side
                   SIA_DF0, SIA_DF1,                // ... the velocity of its Jacobi sweeps
                   SIA_UHD, SIA_VHD,                // ... the stage momenta after the diffusion (sflow_idiff: UHDIFF, VHDIFF)
                   SIA_CG,                          // curvilinear grid: per cell the normal distances of its i- and j-face
                                                    // (fdn) and the Jacobian of sflow_curv::grad5 (xe ye xn yn det), 7 each
                   SIA_LID,                         // X 402 2/3 (sflow_device_hull.cpp): the draft of the rigid hulls (explicit step)
                   SIA_HK, SIA_HS,                  // ... their storage in the eta system (sis_hull)
                   SIA_SPN,                         // X 10 3, semi-implicit step: SIA_SPS at t^n (sflow_momentum_SI::src_lev)
                   SIA_STF, SIA_STV,                // hydraulic structures (A 238 1, sflow_device_struc.cpp): 5 numbers per face (i, j,
                                                    //     0 x 1 y, 1 closed, dt gamma of an open bridge), the discharge of the step
                   SIA_STC,                         // ... 4 numbers per cell next to them (i, j, dt gamma, 1 next to a closed face)
                   SIA_STS, SIA_STQ,                // ... the closed sides of the cells (bytes: 1 x-, 2 x+, 4 y-, 8 y+), their
                                                    //     source of the step [m/s]
                   SIA_SGCI, SIA_SGCV, SIA_SGXI, SIA_SGXV, SIA_SGYI, SIA_SGYV,   // subgrid bathymetry (A 237 1, sflow_device_sub.cpp):
                                                    //     the tables of the cells, the x- and the y-faces, 6 numbers per entry and
                                                    //     3 per level (sflow_device_sub_kernels.h)
                   SIA_SGW, SIA_SGO, SIA_SGD, SIA_SGM,       // ... the water V(eta) of the cells, what they owe from the last step,
                                                    //     V(eta) - eta, the largest level of the run
                   SIA_SGU, SIA_SGV, SIA_SGUS, SIA_SGVS,     // ... the velocities of the faces, those after the advection
                   SIA_SGKX, SIA_SGKY, SIA_SGJX, SIA_SGJY,   // ... the mass flux dissipation (A 231): its coefficient over the
                                                    //     distance of the cells, its difference of eta, then its flux
                   SIA_N};

//  arrays of the non-hydrostatic pressure (A 220 2/3; sflow_device_nh.cpp), after the ones above; without it they are
//  empty.  After NHA_N: the coarse levels of the eta solve (six arrays each), of the multigrid of the coupled solve
//  (matrix, solution, right-hand side), the Krylov vectors of FGMRES (two arrays each: d and P)
enum sfl_nh_array {NHA_WH=SIA_N, NHA_AWO, NHA_WHP,      // W H, the divergence of its advection, its predictor
                   NHA_NU, NHA_NV, NHA_UM1, NHA_VM1,    // U^n, V^n, U^{n-1}, V^{n-1}
                   NHA_ACT, NHA_PHI, NHA_LC0, NHA_CST,  // non-hydrostatic cells, bed acceleration, h^3 lap(eta^n), constant
                   NHA_P, NHA_PO,                       // P = p/W 1 and the one of the step before
                   NHA_DNX, NHA_DNY, NHA_QNX, NHA_QNY,  // the increment of the cell momentum, of the face discharge
                   NHA_K1X, NHA_K1Y, NHA_K2X, NHA_K2Y,  // constants of the faces: mass row, constraint
                   NHA_CC, NHA_CX, NHA_CY, NHA_M5, NHA_M2,               // 18 (planes of N), 5, 5, 5, 5 numbers per cell
                   NHA_BE, NHA_BP, NHA_YE, NHA_YP, NHA_LP, NHA_FX, NHA_FY, NHA_CE, NHA_CP, NHA_R, NHA_ZA, NHA_ZB,
                   NHA_ZERO, NHA_SC,
                   //  the explicit step with the non-hydrostatic pressure (sflow_device_ex.cpp): WH of the stage states 1, 2
                   //  (0: NHA_WH), W, the fluxes of WH, Un, Vn, Uest, Vest, the gradient of the level and h^3 lap(eta) of the
                   //  dispersion term, its force, the right-hand side of the pressure, the ghost cell a solid copies its wet
                   //  flag from, the time step of the dispersion term per row block, the non-hydrostatic cells, the walls;
                   //  curvilinear grid: the non-orthogonal vectors of the faces of a cell (sflow_curv::kvec, x+ and y+ face)
                   XNA_WH1, XNA_WH2, XNA_W, XNA_FWX, XNA_FWY, XNA_UN, XNA_VN, XNA_UE, XNA_VE, XNA_GX, XNA_GY, XNA_LD,
                   XNA_FDX, XNA_FDY, XNA_RB, XNA_GS, XNA_RD, XNA_ACT, XNA_XW, XNA_KV,
                   //  ... the state at the start of a step without waits, to run it again (ex_save): eta, el, UH, VH, U, V,
                   //  WH, W, P; the two wet flags
                   XNA_S0, XNA_S1, XNA_S2, XNA_S3, XNA_S4, XNA_S5, XNA_S6, XNA_S7, XNA_S8, XNA_SW0, XNA_SW1,
                   //  wave breaking (A 246 1/2, sflow_device_brk.cpp): the flags of the step, those of the output, the cells of
                   //  a ship (X 10 3), the flags at the start of the step (ex_save); A 248 1: the level at the end of the last
                   //  two explicit steps before the sweep (eta_n of the CPU), in turns
                   XNA_BRK, XNA_BPR, XNA_BSH, XNA_SBK, XNA_BE0, XNA_BE1, XNA_BL0, XNA_BL1,
                   //  turbulence (A 260) and the horizontal diffusion with a viscosity of the cells (A 212 1; A 212 2 with A 260 or
                   //  on a curvilinear grid; sflow_device_turb.cpp): the eddy viscosity, k, eps (omega), those of t^n, the
                   //  production, |S|, the shear velocity, cf, eps/k, the rows (four neighbours, diagonal, right-hand side),
                   //  the gradients of U and V (four per cell), the constants, the distances of the cell centres (x, then y),
                   //  the largest sink (of the step, of the rows), the reductions, k, eps and viscosity at the start of a step
                   //  without waits (ex_save)
                   TUA_NUT, TUA_K, TUA_E, TUA_KN, TUA_EN, TUA_PK, TUA_SS, TUA_US, TUA_CF, TUA_RK, TUA_CO, TUA_DG, TUA_RH,
                   TUA_GR, TUA_CN, TUA_DP, TUA_RW, TUA_RED, TUA_SK, TUA_SE, TUA_SN,
                   NHA_N};

//  parameters of a launch, in double; a backend converts them to its precision
struct sfl_host_par
{
    int nx, ny, nj, mode, a243, fric, rb, cor, oxm, oxp, oym, oyp, pass;
    int nofilm=0, first=0, hox=0, hoy=0, lx=0, ly=0, lj=0, lg=0, j2=0, g2=0, col=0, slot=0, nb=0;
    double g, dt, a, a244, a531, psi, wdc, eps;
    double th=0.0, r=1.0, a232=0.0, stc=0.0, fts=0.0, ff=1.0, ffm=1.0;
    int fast=0, nh=0, hq=0, lap=0, dw=0, ngl=0, ship=0, dc=0, ncc=0, ndg=0, xbeach=0, xps=0, xfd=0, nhm=0;
    double cwn=0.0, adisp=1.0, bdisp=0.0, c=0.0, kw=0.0, nu=0.0, lvo=0.0, lvl=0.0, ctol=0.0;
    int ngen=0, gsw=0, gwm=0, gwl=0;
    double gwd=0.0;
    double gr=0.0;
    int io=0, fall=0;
    int curv=0;
    int nst=0;                  // hydraulic structures (A 238 1; sflow_device_struc.cpp)
    int tg=1, nlv=0, nnu=0, nnc=0, gno=0;
    int mw=0;
    int mev=0, mlaw=0, mnw=0, mcurv=0;
    double mtw=0.0, mra=0.0, mrp=0.0, mcap=0.0, mflo=0.0;
    int wvf=0, mzf=0;
    double wvr=0.0, mzc=0.0;
    int a246=0, a248=0, bn=0, brl=1;   // bn: the slot of the level of the last step (XNA_BE0, XNA_BE1; the host only)
    double a247=0.0, a249=0.0, a355=0.0, dxm=1.0, nub=0.0, bg=9.81;
    int rig=0;                  // X 402 2/3, the explicit step: the draft of the rigid hulls (SIA_LID)
    double adis=0.0;            // the semi-implicit step: the mass flux dissipation (A 231)
    int tu=0, tud=0, tup=0;     // turbulence (A 260; sflow_device_turb.cpp)
    int bri=0;                  // the explicit step: a free outfall at the outflow side of B 60
    int ewt=0;                  // cells at an edge with a given level above their bed (set_edgewet)
    int thg=0;                  // theta of the gravity term in fast flow: 1 A 210 11, 2 A 210 12/13 (sflow_momentum_SI::fast_theta)
    int nux=0;                  // the explicit diffusion A 212 1: the breaking viscosity up to the limit of the step
    double nbf=1.0;             // the semi-implicit step: the weights of the beach to this power
    double sgq=1.0e-12, sge=1.0e-8;   // subgrid bathymetry (A 237 1; sflow_device_sub.cpp)
    int vg=0;                         // vegetation (A 239 1)
    int hyd=0, sht=0, nwl=0, tlv=1, inf=0, hsg=0;   // REEF3D::HYDRO (sflow_device_hydro.cpp)
    double hrr=0.0, hev=0.0, hop=0.0, hof=0.0;
};

//  A backend runs the kernels on the arrays.  Launches are queued in order
//  and completed at sync(); the arrays are visible to the host (unified
//  memory on Apple Silicon) and may be used by it only between sync() and
//  the next launch.
//  the parameters in the precision of a backend
template<class PAR,class REAL> void sfl_par_from(PAR &Q,const sfl_host_par &H)
{
    Q.nx=H.nx; Q.ny=H.ny; Q.nj=H.nj; Q.mode=H.mode; Q.a243=H.a243; Q.fric=H.fric; Q.rb=H.rb;
    Q.cor=H.cor; Q.oxm=H.oxm; Q.oxp=H.oxp; Q.oym=H.oym; Q.oyp=H.oyp; Q.pass=H.pass;
    Q.nofilm=H.nofilm; Q.first=H.first; Q.hox=H.hox; Q.hoy=H.hoy;
    Q.lx=H.lx; Q.ly=H.ly; Q.lj=H.lj; Q.lg=H.lg; Q.j2=H.j2; Q.g2=H.g2; Q.col=H.col; Q.slot=H.slot; Q.nb=H.nb;
    Q.g=REAL(H.g); Q.dt=REAL(H.dt); Q.a=REAL(H.a); Q.a244=REAL(H.a244); Q.a531=REAL(H.a531);
    Q.psi=REAL(H.psi); Q.wdc=REAL(H.wdc); Q.eps=REAL(H.eps);
    Q.th=REAL(H.th); Q.r=REAL(H.r); Q.a232=REAL(H.a232);
    Q.stc=REAL(H.stc); Q.fts=REAL(H.fts); Q.ff=REAL(H.ff); Q.ffm=REAL(H.ffm);
    Q.fast=H.fast; Q.nh=H.nh; Q.hq=H.hq; Q.lap=H.lap; Q.dw=H.dw; Q.ngl=H.ngl; Q.ship=H.ship; Q.dc=H.dc; Q.ncc=H.ncc; Q.ndg=H.ndg; Q.xbeach=H.xbeach; Q.xps=H.xps; Q.xfd=H.xfd; Q.nhm=H.nhm;
    Q.cwn=REAL(H.cwn); Q.adisp=REAL(H.adisp); Q.bdisp=REAL(H.bdisp); Q.c=REAL(H.c); Q.kw=REAL(H.kw); Q.nu=REAL(H.nu); Q.lvo=REAL(H.lvo); Q.lvl=REAL(H.lvl); Q.ctol=REAL(H.ctol); Q.cpad=REAL(0.0);
    Q.gwm=H.gwm; Q.gwl=H.gwl; Q.gwd=REAL(H.gwd); Q.gwpad=REAL(0.0);
    Q.ngen=H.ngen; Q.gsw=H.gsw; Q.gr=REAL(H.gr); Q.gpad=REAL(0.0);
    Q.io=H.io; Q.fall=H.fall;
    Q.curv=H.curv; Q.nst=H.nst;
    Q.tg=H.tg; Q.nlv=H.nlv; Q.nnu=H.nnu; Q.nnc=H.nnc; Q.gno=H.gno; Q.gnpad=0;
    Q.mw=H.mw; Q.mwpad=0;
    Q.mev=H.mev; Q.mlaw=H.mlaw; Q.mnw=H.mnw; Q.mcurv=H.mcurv;
    Q.mtw=REAL(H.mtw); Q.mra=REAL(H.mra); Q.mrp=REAL(H.mrp); Q.mcap=REAL(H.mcap); Q.mflo=REAL(H.mflo); Q.mfpad=REAL(0.0);
    Q.wvf=H.wvf; Q.mzf=H.mzf; Q.wvr=REAL(H.wvr); Q.mzc=REAL(H.mzc);
    Q.a246=H.a246; Q.a248=H.a248; Q.a247=REAL(H.a247); Q.a249=REAL(H.a249); Q.a355=REAL(H.a355); Q.dxm=REAL(H.dxm);
    Q.nub=REAL(H.nub); Q.bg=REAL(H.bg);
    Q.rig=H.rig; Q.brl=H.brl;
    Q.adis=REAL(H.adis); Q.adpad=REAL(0.0);
    Q.tu=H.tu; Q.tud=H.tud; Q.tup=H.tup; Q.bri=H.bri; Q.nux=H.nux;
    Q.ewt=H.ewt; Q.thg=H.thg;
    Q.nbf=REAL(H.nbf); Q.nbpad=REAL(0.0);
    Q.sgq=REAL(H.sgq); Q.sge=REAL(H.sge); Q.vg=H.vg; Q.vgpad=0;
    Q.hyd=H.hyd; Q.sht=H.sht; Q.nwl=H.nwl; Q.tlv=H.tlv; Q.inf=H.inf; Q.hsg=H.hsg; Q.hrr=REAL(H.hrr); Q.hev=REAL(H.hev); Q.hop=REAL(H.hop); Q.hof=REAL(H.hof);
}

class sflow_device_backend
{
public:
    virtual ~sflow_device_backend(){}

    //  "Metal GPU Apple M3 Max", "reference (CPU, single precision)"
    virtual std::string name() const=0;

    //  32 or 64: the size of a number in the arrays
    virtual int bits() const=0;

    //  one block of zeroed memory for all arrays; null with a message
    virtual char* alloc(long bytes,std::string &err)=0;

    //  queue a kernel; off: the byte offsets of the arrays in the block
    virtual void launch(const sfl_host_par &P,const sfl_launch &L,const long *off)=0;

    //  wait for everything queued; false with a message if the device failed
    virtual bool sync(std::string &err)=0;
    //  the launches so far start on the device, without waiting for them (the host goes on meanwhile; sync waits)
    virtual void flush() {}

    //  seconds the device was busy (Metal: GPU start to end of every command
    //  buffer); 0 where not measured
    virtual double busy() const {return 0.0;}

    //  Several grids of a multi-block grid on one device (sflow_f_device_mb.cpp): share - the launches of this backend go
    //  into the command stream of lead (one queue, in order; flush and sync are those of lead), launch_x - a kernel whose
    //  arrays are in the memory of other backends of the same kind: aoff the byte offset of argument n in the memory of
    //  own[n] (nullptr: this backend)
    virtual void share(sflow_device_backend *lead) {}
    virtual void launch_x(const sfl_host_par &P,const sfl_launch &L,const long *aoff,sflow_device_backend *const *own)=0;
};

//  The Metal backend (sflow_device_metal.cpp) is part of every macOS build;
//  -DREEF3D_NO_METAL leaves it out.
#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
#define REEF3D_SFLOW_METAL 1
sflow_device_backend* sflow_device_metal_create(std::string &err);
#else
#define REEF3D_SFLOW_METAL 0
#endif

class sflow_device
{
public:
    //  why N 60 cannot run this case; empty if it can.  After the
    //  initialisation of SFLOW (the objects of the coupled models exist)
    static std::string unsupported(lexer*,fdm2D*,ioflow*);

    //  the backend of N 60; err if it is not available
    //  ngen: the cells of the generation zone of the relaxation wave generation (B 98 2, set_gen), 0 without it
    //  tlo, thi: cells of the lexer's grid left out at its -i and +i ends (a block of a multi-block grid with an open
    //  face, B 522: its open face is the edge of the device's grid, the extra cells beyond it the ghost cells of the
    //  edge); the device's cell i is the lexer's cell i + tlo
    sflow_device(lexer*,fdm2D*,std::string &err,int ngen=0,int tlo=0,int thi=0,
                 const sflow_device_waves *gw=nullptr);
    ~sflow_device();

    bool ok() const {return be!=nullptr;}
    std::string name() const;

    //  the state of fdm2D to the device (start of the run)
    void push(lexer*,fdm2D*);

    //  checkpoints (P 48, I 45): the whole state of the device - its arrays as they are, the parameters of the step,
    //  which array holds the current wet flags and level - so that a restart on the same device and grid continues
    //  the run as it was (save waits for the device); restore: false with a message if the state is not of this
    //  device (precision, grid, arrays)
    void save(std::vector<double>&);
    bool restore(const std::vector<double>&,std::string&);

    //  one time step p->dt (queued); mid: host work while the device runs it
    void step(lexer*);
    void step(lexer*,const std::function<void()> &mid);

    //  The explicit step in its parts, for the blocks of a multi-block grid (G 50 1, sflow_f_device_mb.cpp): the cells
    //  around a block take the stage input of the cells they stand for before every stage.  step_begin, step_stage
    //  for s = 0 .. rk-1, step_finish are step() without mid
    void step_begin(lexer*);
    void step_stage(int s);
    void step_finish();
    void step_sweep();
    int rk_stages() const {return rk;}
    //  waits for the device (false: it failed)
    bool wait();
    //  the launches so far start on the device without waiting for them (several devices: all start, then all wait)
    void flush();
    //  the cells dq take the whole state of the explicit step of the cells sq of the device src (the same precision):
    //  the levels and momenta of the three stage states, the velocities, both wet flags; with the device waited for
    void mb_copy(const sflow_device &src,const std::vector<long> &dq,const std::vector<long> &sq);
    //  the cells dq outside the domain: dry, still, at the level eta (sflow_amr::eval_fill)
    void mb_outside(const std::vector<long> &dq,const std::vector<double> &eta);
    //  of the last timestep(): the largest (|u| + c)/dx + (|v| + c)/dy over the wet cells, 0 if none
    double cfl_sigma() const {return tsg;}
    //  the cell velocities and the wet flags after the last stage (before step_finish), with the device waited for
    void mb_cells(const std::vector<long> &q,std::vector<double> &u,std::vector<double> &v,std::vector<int> &w) const;

    //  Open edges (B 520 methods 3-6), side 1: x-, 2: x+, 3: y-, 4: y+.  Before a step, with the device waited
    //  for: the cells along an edge (edge_get: level, depth, velocities, wet flag of cell n), from which the
    //  host sets the ghost cells of the step (sflow_f::device_edges), and that state to the device (edge_set:
    //  own = the level eg is held over the step, otherwise the ghost cells take the level of the cell)
    bool edge_open(int side) const;
    //  ... of the cell n along it: 1 an open edge of B 520, 2 the inflow of B 60, 3 its outflow, 4 a patch outlet, 5 a patch
    //  inlet (B 440-442), 0 closed; edge_fsf: a patch with a given water level (B 413, B 422)
    int edge_kind(int side,int n) const {return ekind[side].empty() ? 0 : ekind[side][n];}
    bool edge_fsf(int side,int n) const {return !efsf[side].empty() && efsf[side][n]!=0;}
    bool edge_patches() const {return epatch;}
    //  the cells at an edge whose given level lies above their bed (fdm2D::edgewet, set with the ghost cells of the step):
    //  they get wet from outside
    void set_edgewet(const std::vector<int>&);
    int edge_cells(int side) const {return side<=2 ? ny : nx;}
    //  the cell n along an edge in the indices of the lexer
    void edge_lij(int side,int n,int &i,int &j) const {i=(side==1 ? 0 : side==2 ? nx-1 : n) + io; j=side==3 ? 0 : side==4 ? ny-1 : n;}
    //  the lexer's index of the device's cell q, the device's cell of the lexer's cell i (the grid left out: tlo, thi)
    long hq(long q) const {return q+qo;}
    int grid_nx() const {return nx;}
    long cells() const {return N;}
    int dev_i(int li) const {return li-io;}
    void edge_get(int side,int n,double &eta,double &wl,double &u,double &v,int &wet) const;
    //  ... own 2: the level eg where the cell is wet in a stage, else that of the cell
    void edge_set(int side,int n,int own,double eg,double ug,double vg);

    //  waits for the device; the time step of the next step from the state
    //  (sflow_etimestep): p->dt, p->dt_old, p->umax, p->vmax.  False if the
    //  device failed or the state is not finite (p->umax is then NaN)
    bool timestep(lexer*,ghostcell*);

    //  the state of the device to fdm2D: eta, WL, hp, UH, VH, U, V and the
    //  wet flags of the cells (the caller sets ghost cells and diagnostics)
    //  pre (semi-implicit step): the state before the wetting and drying sweep after the step, from which the CPU
    //  step takes the staggered diagnostics (sflow_momentum_SI::cell_update)
    void pull(lexer*,fdm2D*,bool pre=false);
    void pull_box(lexer*,fdm2D*,int i0,int i1,int j0,int j1,bool pre=false);   // the fields of a box of cells only (wave gauges, probes);
                                                                                // pre: the semi-implicit step before its wetting and drying sweep

    //  seconds: the device busy, the host waiting in timestep() and pull()
    double busy_time() const;
    double wait_time() const {return twait;}
    //  the launches and waits of the run; REEF3D_SFLOW_DEVICE_PROFILE=1: each launch waited for, the time of each kernel
    //  (Metal: on the GPU) - the table of the kernels by their time
    long launches() const {return nlaunch;}
    long syncs() const {return nsync;}
    double launch_time() const {return tlaunch;}
    std::string profile(int steps) const;
    long memory_bytes() const {return bytes;}

    //  The semi-implicit step (A 210 11/12/13; sflow_device_si.cpp).  semi_implicit(): the device runs it.  Before a step,
    //  with the device waited for, the host sets the edges (sflow_momentum_SI::device_edges): si_edge_get gives the
    //  cell n along side (1: x-, 2: x+, 3: y-, 4: y+) and the discharge of its edge face, si_edge_set takes the 14
    //  numbers of the edge at that cell (sflow_device_si_kernels.h)
    void faces_before(lexer*,fdm2D*,int i0,int i1,int j0,int j1);              // explicit step: P and Q with the wet flags before the sweep at its end
    bool semi_implicit() const {return si;}
    bool si_first() const {return sfirst;}
    void si_edge_get(int side,int n,double &eta,double &wl,double &u,double &v,double &uh,double &vh,int &wet,double &q) const;
    void si_edge_set(int side,int n,const double *e);
    double si_edge_q(int side,int n) const;      // the discharge of the face
    void si_step(lexer*);
    //  ... with mid() on the host while the device runs the first stage of the predictor (A 210 12/13; A 210 11: before
    //  the step); mid may write arrays the first stage does not read (the ship pressure, SIA_SPS)
    void si_step(lexer*,const std::function<void()> &mid);
    //  ... in its parts (multi-block grids, sflow_f_device_mb.cpp): si_begin; per stage s of the predictor si_stage_a(s),
    //  si_stage_b(s) (one step, A 210 11: si_stage_b(0) alone); si_assemble; the solve (si_solve on one grid); si_finish
    void si_begin(lexer*);
    void si_stage_a(int s);
    void si_stage_b(int s);
    void jump_exchange();
    void si_stage_g(int s);                 // ... SSP-RK: si_stage_b is si_stage_g (ghost cells), si_stage_f (fluxes)
    void si_stage_f(int s);
    void si_assemble();
    void si_solve();
    void si_finish();
    int si_stages() const {return srk;}
    //  ... si_finish in its two parts: the faces, the level and the cells of t^n+1, then the sweep at the end of the step
    void si_end();
    void si_sweep();

    //  The eta system over all blocks of a multi-block grid (sflow_f_device_mb.cpp): CG with the scalars summed over the
    //  devices by the host, the matrix-vector product with the directions of the cells around a grid from the grids that
    //  hold them, the V-cycle of every grid as additive Schwarz (the cells around the grid out of the vectors).
    //  mb_mask: 1 the rows of this grid (its own cells), 0 the others
    void mb_mask(const std::vector<char> &row);
    void mb_si_rows(int pass);              // si_rows (pass 1: from the last increment), the residual of the rows
    void mb_prec_dot(int slot);             // z = M r, the partial sums r.z (sc slot) and r.r (sc 1)
    void mb_pupd(int col,int slot);         // p = z + beta p (col 1: p = z)
    void mb_pupd_rows(int col,int slot);    // ... on the rows of this grid only (the cells around it: mb_fill_pp)
    //  the cells dq of this grid: p = z + beta p of the cells sq of src (as its mb_pupd will set them; src not yet run)
    void mb_fill_pp(const sflow_device &src,const std::vector<long> &dq,const std::vector<long> &sq,int col,int slot);
    void mb_ap_dot();                       // Ap of the rows, the partial sum p.Ap (sc 0)
    void mb_xr(int slot);                   // x += alpha p, r -= alpha Ap
    double mb_sc(int k) const {return get(SIA_SC,k);}

    //  ... with the GPU alone (no host between the iterations): mb_share - the launches of this grid in the command stream
    //  of lead; mb_xlist - the cells dq of this grid and sq of a source grid as the copy list from position at; mb_xcopy -
    //  the arrays a and ab of the cells of the list (at, n) from src, queued; mb_xfill_pp - mb_fill_pp, queued;
    //  mb_xsum - the scalars s0 (and s1 >= 0) summed over the grids D (at most 16) into every one, queued; mb_cgini -
    //  r0.r0 (sc 6; r0 < 0: sc 1) and the count of the iterations (sc 8); mb_xr_tol - mb_xr that stops changing x and r once
    //  sc 1 <= ctol sc 6
    void mb_share(sflow_device &lead);
    void mb_xlist(const std::vector<long> &dq,const std::vector<long> &sq,long at);
    void mb_xcopy(const sflow_device &src,const std::vector<int> &a,const std::vector<int> &ab,long at,long n);

    //  ... the flags the sweep at the end of the semi-implicit step has left on the source as those this grid's sweep starts
    //  from (the ring of the native grid): launched, and on the host
    void mb_xcopy_swept(const sflow_device &src,long at,long n);
    void mb_copy_swept(const sflow_device &src,const std::vector<long> &dq,const std::vector<long> &sq);
    void mb_xfill_pp(const sflow_device &src,long at,long n,int col,int slot);
    static void mb_xsum(const std::vector<sflow_device*> &D,int s0,int s1);
    void mb_cgini(double r0);
    void mb_xr_tol(int slot,double ctol);
    //  the eta solve of the multi-block grids with fewer launches (sil_apm, sil_sums2, z unmasked; the same numbers)
    void mb_fuse(bool f) {xfuse=f;}
    //  mb_cells in two parts: the cell velocities and the wet flags as they are now kept on the device (queued), then read
    //  by the host after a later wait
    void mb_cells_keep();
    void mb_cells_kept(const std::vector<long> &q,std::vector<double> &u,std::vector<double> &v,std::vector<int> &w) const;

    //  the maxima of the run (P 112, P 115) on the device: after a step from P 113 on (t the time, dtw the part of the
    //  step in the window, start: the first step of the window); to the host when it writes: f(q, v) for every cell
    //  of the grid, q its lexer index, v the fields max_eta .. class (sflow_print_max::device_set, sflow_amr::max_set)
    bool max_active() const {return mxon;}

    //  W 200: the wind stress and the air pressure gradient of the step from met_forcing (after met_forcing::update at
    //  the start of the step, on the host)
    bool met_forcing_on() const {return (P.mw&3)!=0;}
    void met_set(lexer*,fdm2D*);
    //  ... evaluated on the device from the file of W 200 2 (mev: sis_mcell, sis_mgrad); met_step instead of met_set
    bool met_on_device() const {return (P.mw&3)!=0 && mev;}

    //  REEF3D::SEASTATE (A 750 1/2; sflow_device_seastate.cpp): the wave fields of the grid from the host after a wave step
    //  or an exchange (the device idle), and every step, after the met forcing, the force with its ramp
    //  Sediment transport (S 10, sflow_f_device_sed.cpp): the bed update is host work at the end of a step, after the last
    //  stage and before the wetting and drying sweep, as in the CPU step.  bed_step: set for the steps with a bed update,
    //  the device is at that point when it is called; bed_pull: the fields there; bed_set: the still water depth of
    //  b to the device, the water column of the cells is kept
    std::function<void()> bed_step;
    //  REEF3D::HYDRO, the pipe network (R 120): host work after the losses of the step; hydro_get: the water, UH, VH and WH
    //  of a cell there, hydro_add: the changes of the cells (i, j, water [m], factor of the momentum), queued
    std::function<void()> hydro_step;
    void hydro_get(int i,int j,double *v) const;
    void hydro_add(const std::vector<std::array<double,4>> &c);
    void bed_pull(lexer*,fdm2D*);
    void mild_beds(lexer*,fdm2D*);
    void bed_set(lexer*,fdm2D*);
    void bed_here();
    //  ... a block of a multi-block grid, its step and sweep done: the sweep again with the new bed
    void bed_sweep();
    bool waves_on() const {return P.wvf!=0;}
    void waves_set(lexer*,fdm2D*);
    void waves_step(double ramp);
    void waves_vortex(int E,int L,int W);
    void met_ini(lexer*);
    void met_step(lexer*);
    void max_step(double t,double dtw,bool start,double p114,double ydir);
    void max_pull(const std::function<void(long,const double*)> &f);
    //  the water of the cells q with the weights a, without the film of the semi-implicit step (sflow_amr::mass)
    double mb_mass(const std::vector<long> &q,const std::vector<double> &a) const;
    void mb_sc_set(int k,double v) {set(SIA_SC,k,v);}
    void mb_wd_pass();                      // the new wet pattern after a solve (WDUPD, the dry rows without an exit, islands)
    void mb_wd_begin();                     // ... its launches (all devices start, then mb_wd_end waits for each)
    void mb_wd_end();
    long mb_changed(const std::vector<long> &rows) const;   // rows whose pattern changed in the last pass
    double si_tol() const {return stol;}
    //  A 233 1: the eta solve of this step starts from the extrapolated level (si_begin); si_guess_off: from zero after
    //  all (multi-block: every grid starts the same way); the residual of the zero start (sc 19) after si_rows_guess
    bool si_guess() const {return sguse;}
    void si_guess_off();
    double si_rr_zero(double rr) const {const double z=get(SIA_SC,19); return (sguse && z>0.0) ? z : rr;}
    int si_wdmax() const {return wdmax;}
    void mb_set_counts(int it,int wd) {siter=it; swd=wd;}   // the iterations and passes of the solve over all blocks
    //  the cells dq take the arrays a (numbers) and ab (bytes) of the cells sq of src
    void mb_copy_arrays(const sflow_device &src,const std::vector<int> &a,const std::vector<int> &ab,
                        const std::vector<long> &dq,const std::vector<long> &sq);
    bool si_timestep(lexer*,ghostcell*);
    void si_timestep_launch();     // its launches only (si_timestep waits and finishes)
    int si_iterations() const {return siter;}
    int si_wd_iterations() const {return swd;}     // solves of the wetting and drying iteration of the last step
    long si_wd_dry() const {return sdry;}          // rows of its last pattern without wet area
    bool si_wd() const {return wdmax>1;}
    int si_wd_islands() const {return sisl;}       // dry islands it made wet again
    bool si_wd_singular() const {return ssing;}    // a singular system was solved again with regular dry rows
    const std::string& failure() const {return fail;}

    //  the non-hydrostatic pressure (A 220 2/3) of the semi-implicit step: iterations of the coupled solve of the last
    //  step, solves of its wetting and drying iteration
    bool nonhydrostatic() const {return nh;}
    int nh_iterations() const {return nhit;}
    int nh_wd_iterations() const {return nhwd;}
    double si_volume() const {return svol;}

private:
    void launch(int k,const int *a,int na);
    void launch(int k,const int *a,int na,int gx,int gy);
    void si_ini(lexer*,fdm2D*);
    void curv_cg(lexer*);
    void launch_one(int k,const int *a,int na,int gx);
    void xlaunch(int k,int na,const sflow_device *const *dv,const int *arr,int gx,int gy);
    template<class R> void pull_range(lexer*,fdm2D*,int i0,int i1,int j0,int j1,bool pre);
    void si_push(lexer*,fdm2D*);
    void si_level(int l);
    void si_half(int l,int col);
    void si_vcycle();
    void si_sums(int part,int row,int slot);
    void si_dots(int a0,int a1,int slot);
    void si_rows(int pass,double pdry);
    void si_levels();                       // the operators of the levels of the eta solve
    bool si_cg(double &rr0,int mode=0);
    long si_islands(long &dry);
    int si_la(int l,int k) const;
    void nh_ini(lexer*);
    void nh_push(lexer*,fdm2D*);
    void nh_assemble(int E,int L,int W);
    void nh_solve(int E,int L);
    void nh_apply(int e,int p,int ye,int yp);
    void nh_precond(int ve,int vp,int ze,int zp);
    void nh_vcycle(int x0,int b0);
    void nh_half(const int *a,int col);
    void nh_dot(int ae,int ap,int be,int bp,int slot);
    bool nh_wait(double *sc,int n,int at);
    int nh_c5(int l) const {return nhc0 + 3*(l-1);}
    int nh_p5(int l) const {return nhp0 + l;}         // the matrix of level l by colour (nhs_pack); nhl: the one of A 220 3
    int nh_v(int k) const {return nhv0 + k;}
    int nh_z(int k) const {return nhv0 + 2*(nhm+1) + k;}
    void stage(int in,int out,double a);
    void edges(int lv,int pass,int src=-1);
    long edge_q(int side,int n) const;
    double get(int a,long q) const;
    void set(int a,long q,double v);

    sflow_device_backend *be=nullptr;
    char *base=nullptr;
    std::vector<long> off;
    long bytes=0;
    bool si=false;           // the semi-implicit step
    bool sfirst=true;        // its first step
    bool sguess=false;       // A 233 1: the eta solve (hydrostatic) starts from the level extrapolated from the last two steps
    bool sguse=false;        // ... in this step (not the first step, the time step within 0.2 to 5 times the last one)
    void si_rows_guess(bool mask);   // ... the rows of the first solve: r.r of the zero start into sc 19, then r = r1 - A d
    int le=0;                // the arrays of the level of the current state (the semi-implicit step: 0 and 1 in turn)
    std::vector<int> slx, sly;   // cells of the levels of the eta solve
    int snb=0;               // partial sums per row
    int siter=0;             // iterations of the last eta solve
    double stol=1.0e-5;      // its tolerance (residual of the increment against the first one)
    double svol=0.0;         // volume after the last step
    double wavecr=10.0, dtcap=0.0;                   // sflow_timestep_SI
    int wdmax=1;             // solves of the wetting and drying iteration (A 229): 20, off 1
    int swd=0;               // ... of the last step
    long sdry=0;             // dry rows of its last pattern
    int sisl=0;              // dry islands made wet in the last step
    std::vector<char> spr;   // rows of an island made wet in this step (once per step)
    bool sprset=false;
    bool ssing=false;        // the last step solved a singular system again with regular dry rows
    int srk=1;               // stages of the predictor: 1 (A 210 11), 2, 3 (SSP-RK, A 210 12/13)
    sfl_host_par P;
    int nx=0, ny=0, ni=0, nj=0, nb=0;
    std::vector<int> ekind[5], efsf[5];   // the kinds of the cells along the edges (sfl_edge_kinds)
    bool epatch=false;
    std::vector<long> ewl;   // the cells of SFA_EWT
    int io=0;                // the cells of the lexer's grid left out at -i (tlo)
    bool tslaunched=false;   // si_timestep_launch has queued the reduction
    bool mxon=false;         // the maxima of the run on the device (P 112, P 115)
    bool mev=false;          // W 200 evaluated on the device (met_step)
    long mnw=0;              // ... the nodes of the window of a record
    int mrec[2]={-2,-2};     // ... the records on the device
    class met_forcing *mfo=nullptr;
    bool swept=false;        // the sweep at the end of an explicit step has run: the flags before it are in the other array
    long qo=0;               // io*nj: the lexer's index of the device's cell q is q + qo
    double tsg=0.0;          // timestep(): the largest signal speed per cell size
    long N=0;
    int bits=32;
    int rk=3;        // stages
    int wc=0;        // the array of the current wet flags
    bool anyopen=false;
    double twait=0.0;
    std::string fail;

    bool nh=false;           // the non-hydrostatic pressure (A 220 2/3)
    bool prof=false;         // REEF3D_SFLOW_DEVICE_PROFILE
    std::vector<double> ktime;
    std::vector<long> kcnt;
    double tlaunch=0.0;
    long nlaunch=0, nsync=0;
    void counted_launch(const sfl_launch&);
    bool idiff=false;        // the horizontal diffusion of the semi-implicit step (A 212 1/2)
    //  turbulence and the diffusion with a viscosity of the cells (sflow_device_turb.cpp)
    int tum=0;               // A 260 1 k-eps, 2 k-omega, 3 Prandtl, 4 parabolic
    bool tdf=false;          // the viscosity of the cells (TUA_NUT) is on: A 260, A 212 1 or a curvilinear grid
    bool dexp=false;         // A 212 1: explicit
    bool town=false;         // A 260 3/4 from the state of the stage in the diffusion (sflow_ediff::own_eddyv)
    double tgeo=0.0;         // curvilinear grid: the largest row sum of the implicit diffusion over the viscosity
    double tvm=0.0, ttr=-1.0, trw=1.0;   // of the last step: the largest viscosity, transport over sink and 1/dt, sink of eps
    double tdt=0.0;          // ... its time step
    int tusw=0, tupn=0;      // ... sweeps of a solve and passes of the step
    long tubytes(int a,long w) const;    // the size of the arrays
    void tu_ini(lexer*,fdm2D*);
    void tu_begin();
    void tu_grad(int W);
    void tu_diffusion(int E,int L,int W,int uhs,int vhs,int c0,int c1,int wv);
    void tu_solve(int c);
    void tu_step(int E,int L,int W);
    void tu_reduce(int W);
    double tu_dtv(lexer*);
    int dsweeps(lexer*,double);   // ... the Jacobi sweeps of a stage with the weight 1 - a of the stage
    double drho=0.0;              // ... the largest eigenvalue of their iteration (the Chebyshev weights with A 246 2)
    void diffusion(lexer*,int,int,int,int,int,int c0=1,int c1=2,int wv=-1);   // ... of the stage momenta UHs, VHs into SIA_UHD, SIA_VHD (eta, el, wet of t^n)
    int nhm=20;              // FGMRES(m)
    int scgcur=2, scgit=0;   // the state of a solve of si_cg queued with mode 1
    bool sgood=true;         // the result of the wait of the caller between si_cg modes 1 and 2
    bool wdmerge=true;       // the wet/dry counts queued with the solve, one wait for both (REEF3D_SFLOW_DEVICE_WDMERGE 0: two)
    long nhcoarse=4096;      // the coarsest level of the multigrid of the coupled solve: at most this many cells (nhl grows)
    bool cfuse=true;         // the coarse levels of the V cycles and the sums of the dot products in launches of one group
    long cmax=8192;          // of work items (REEF3D_SFLOW_DEVICE_CFUSE 0: off); from the first level of at most cmax cells
                             // (REEF3D_SFLOW_DEVICE_CMAX)
    bool xfuse=false;        // mb_fuse
    bool nhgs=true;          // its scalars on the device, one wait per cycle (REEF3D_SFLOW_DEVICE_NHSYNC 1: a wait per step)
    int nhpred=4, nhpad=0, spred=4;   // ... the steps queued without a wait: the ones of the last solve plus nhpad (REEF3D_SFLOW_DEVICE_NHPAD)
    long nhmore=0;           // ... steps after the wait of a cycle (the prediction too low)
    void nh_step(int jj);
    void nh_gmres(int &it,double &rel,double &bn,int maxit,int E=-1,int L=-1);
    void nh_counts(int E,int L);
    bool nhcounted=false;
    int nhl=4, nhnu=2, nhnc=2, nhh2=3;    // multigrid of the matrix of psi: levels, sweeps (two before and after: about a fifth
                                          // fewer iterations than one; REEF3D_SFLOW_DEVICE_NHNU); sweeps of the A 220 3 matrix
    //  solids inside the grid: the ghost cells the CPU fills from the boundary list (sflow_momentum_func::vel_bc),
    //  in its order: cell, step outwards, ghost depth, 1 a face of x (2 of y)
    int ngl=0;
    int ngt=0;               // the single copies of the ghost list, each ghost cell once (its last entry)
    bool gpar=false;         // ... no copy reads a ghost cell of another: one work item per copy (sis_solid_ghost_p)
    std::vector<double> gt;
    std::vector<double> gx;  // the copies for the explicit step (sfl_solid_ghost_ep)
    std::vector<double> gn;  // curvilinear grid: the normals of the wall faces of gl, then of gx (sflow_curv::wall_mirror)
    int nqo=0;               // the explicit step with in- and outflow (B 60): the faces of the outflow side (SFA_QOS)
    bool qostep=false;       // ... a step has been made
    int nout=0;              // the explicit step: the cells of the outflow sides that take the level of F 50 2/3 (SIA_OL)
    std::vector<long> olq;   // ... their cells
    template<class R> void pull_out(fdm2D*,int i0,int i1,int j0,int j1);   // ... the level of the step before it in the pulled fields
    int ngx=0, ndg=0;        // ... their number; the corners after the list in gl (dgcslpol4)
    void solid_ghosts();
    void solid_ghosts_e(int lv);   // the explicit step: level, velocities and momenta of the state lv in the solids
  public:
    std::string solid_ghost_info() const
    {
        if(ngl==0) return "";
        return "the ghost cells of the solids inside the grid: "+std::to_string(ngl)+" entries, "+std::to_string(ngt)+" ghost cells"
               +(gpar ? ", a work item each" : " (one reads another: the list in its order, one work item)");
    }
  private:
    std::vector<double> gl;
    void solid_list(lexer*);
    //  the numerical beach (B 99 1/2, iowave::eta_relax, um_relax ...): relaxation towards still water at the end of
    //  the step with the weights of the cells (sflow_momentum_SI::relax)
    bool beach=false;
    //  the relaxation wave generation (B 98 2): the cells of the generation zone, 6 numbers each in SIA_GEN (cell, weight,
    //  the targets of the step: level, u, v, w), towards the wave theory in the level of a stage (sfl_gen_eta) and the
    //  momenta of the stage output (sfl_gen_mom); the semi-implicit step once per step (sis_gen_eta, sis_gen_mom)
    bool gen=false;
    int ngen=0;
    int gwn=0;                    // ... the components of an irregular wave, 0: the targets come from the host
    double gwts=0.0, gwte=1.0e20; // ... its time window
    std::vector<double> gwe;      // ... w, e of the components
  public:
    void set_beach(lexer*,const std::vector<double>&);
    //  ... the semi-implicit step: the step of the explicit scheme (sflow_momentum_SI::beach_dt), 0: the weights as they are
    double beach_dte=0.0;
    //  ... the cells (i, j), their weights and what the generation relaxes (1 level, 2 u, 4 v, 8 w)
    void set_gen(lexer*,const std::vector<int>&,const std::vector<int>&,const std::vector<double>&,int,
                 const sflow_device_waves *gw=nullptr);
    //  ... the targets of the step (4 numbers per cell) and the ramp; between steps (the device is idle)
    void gen_targets(const std::vector<double>&,double);
    //  ... or a first-order irregular wave the device evaluates itself (sflow_device_waves.h; given to the constructor):
    //  the time and the ramp of the step
    bool gen_waves_on() const {return P.gwm>0;}
    void gen_waves(double t,double ramp);
    bool generation() const {return gen;}
    //  the still water depth of the faces as the CPU holds it at walls (the edges of the grid, solids inside it): dfx of
    //  face i|i+1 of cell q, dfy of face j|j+1, with the ghost faces filled by gcsl_start1/2 (sflow_reconstruct::
    //  reconstruct_WL), whole grids in the layout of the slices
    void set_walls(lexer*,const std::vector<double>&,const std::vector<double>&);
    //  the explicit step: the level a wet cell of an outflow side that is no open edge takes at the end of the step (F 50
    //  2/3, sflow_eta::depth_update: wsfout - wd), set before each step
    void set_outlevel(double v);
    //  X 10 3: the ship pressure of the step (the stored sign, minus the pressure on the water) of the cells i0 <= i < i1,
    //  j0 <= j < j1 (row by row) as the level it holds (sflow_momentum_SI::ship_level); the other cells keep theirs
    //  vn: that of the start of the step (semi-implicit step)
    void set_ship(lexer*,int,int,int,int,const std::vector<double> &v,const std::vector<double> &vn);
    //  ... after the windows of all ships: the ghost cells
    void set_ship_end();
  private:
    int nhc0=0, nhv0=0;      // the first array of its coarse levels, of the Krylov vectors
    int nhp0=0;              // ... of the matrices of the smoother by colour
    int nhit=0, nhwd=0;      // iterations of the last coupled solve, solves of its wetting and drying iteration
    double nhtol=1.0e-6;     // relative tolerance (nh_solve)
    //  the explicit step with the non-hydrostatic pressure (sflow_device_ex.cpp)
    bool xnh=false;
    bool xdf=false;          // the explicit step with the diffusion (A 212 1/2)
    lexer *lxp=nullptr;      // the lexer of the step (the sweeps of the diffusion of a stage)
    double xtol=1.0e-12;     // relative tolerance of its pressure (REEF3D_SFLOW_DEVICE_XTOL)
    int xit=0;               // iterations of the last solve
    bool xsync=false;        // its convergence checked at the wait of the time step; true: read by the host after a
                             // predicted number of iterations, one wait per solve (REEF3D_SFLOW_DEVICE_XSYNC 1)
    int xpred=6;             // the predicted number of iterations: the most of the last solves, plus one
    int xns=0;               // the solves of the step
    std::vector<int> xhist;  // the iterations of the last solves
    long xmiss=0, xsolves=0; // solves that ended above the tolerance (without waits), all solves
    double xmaxrel=0.0;      // ... the largest relative residual of those
    std::function<void()> xmid;
    bool xredo=false;        // the step runs again with waits (a solve of it ended above the tolerance)
    int xwc=0;               // the wet flag array of the start of the step
    int xbn=0;               // ... the slot of the level of the step before (A 248 1)
    long xredos=0;           // steps run again
    bool xsaved=false;       // the state of the start of the step is saved (the solves of the step may go without waits)
    bool ex_cg();
    int ex_check();
    void ex_save(bool back);
    void ex_iter(int &cur);
    void ex_count(int it);
    int ex_wh(int lv) const {return lv==0 ? NHA_WH : (lv==1 ? XNA_WH1 : XNA_WH2);}
    void ex_ini(lexer*,fdm2D*);
    void ex_push(lexer*,fdm2D*);
    void ex_neu(int a);
    void ex_wghost(int lv);
    void ex_pre(int in);
    void ex_post(int in,int out);
    void ex_end();
    double ex_dtd();
    //  wave breaking (A 246 1/2, A 248; sflow_device_brk.cpp)
    int brk=0;               // A 246 1 or 2, 0: off
    std::vector<int> bsb;    // the boxes of the cells marked under the ships, four numbers each
    void brk_ini(lexer*,fdm2D*);
    void brk_push(lexer*,fdm2D*);
    void brk_flag(int E,int L,int Eo,int Lo);   // the flags of the cells: the level E, L, the one the rise is from
    void brk_end(int E,int L,int Eo,int Lo);    // the end of the step: the flags of the output, A 248
    void brk_step_end();                        // ... of the explicit step
    void si_brk();                              // the flags of the semi-implicit step
    void gs_ini(lexer*);
  public:
    bool breaking_on() const {return brk>0;}
    long breaking_cells() const;                // the count of the screen (sflow_f::breaking_count)
    void breaking_pull(fdm2D*) const;
    void breaking_ship(lexer*,fdm2D*,int,int,int,int);  // X 10 3: the cells under the hulls, from their level set
    void breaking_ships_off();                          // ... first without the ones of the position before
    bool explicit_nh() const {return xnh;}
    //  turbulence (A 260): k, eps (omega) and the eddy viscosity of the lexer's cell q, from and to the host (the device idle)
    int turbulence_on() const {return tdf ? 1 : 0;}
    void turb_get(long q,double &k,double &e,double &nut) const;
    void turb_set(long q,double k,double e,double nut);
    int turb_sweeps() const {return tusw;}
    int turb_passes() const {return tupn;}
    double turb_rate() const {return trw;}
    int ex_iterations() const {return xit;}
    long ex_misses() const {return xmiss;}
    long ex_redos() const {return xredos;}
    double ex_maxrel() const {return xmaxrel;}
    //  the explicit step with the ship pressure of X 402 1: its level sps (= -pbh); otherwise an array the kernels do not read
    int shp() const {return P.xps!=0 ? SIA_SPS : SFA_DEP;}
    //  ... of X 402 2/3: the draft of the rigid hulls
    int shl() const {return P.rig!=0 ? SIA_LID : SFA_DEP;}
    //  the semi-implicit step: the level of the pressure at t^n
    int shn() const {return shn_on ? SIA_SPN : SIA_SPS;}
    bool shn_on=false;
    //  the sides hydraulic structures close (A 238 1); otherwise bytes the kernels do not read
    int sts() const {return sth!=nullptr ? SIA_STS : SFA_WET0;}

    //  X 402 2/3 (sflow_device_hull.cpp): the hull rigid on the water and the cross flow below it.  The position of a hull
    //  and the impulses of its stations come from the CPU code (6DOF_sflow_rigid.cpp, 6DOF_sflow_cross.cpp) in the
    //  windows around the hulls: the memory of the device is the one of the host, which waits for the stage
    //    explicit step: hull_stage is called after the momentum of each stage (stage, its output level, a, the last one)
    //    semi-implicit step: hull_solve after the first solve of the eta system (true: solve again), hull_end after the
    //    momentum of the step
    struct win {int i0, i1, j0, j1;};        // i0 <= i < i1, j0 <= j < j1
    std::function<void(int,int,double,bool)> hull_stage;
    //    ... hull_ahead: the host work of the step (mid) while the device runs the first stage, not after the last one
    bool hull_ahead=false;
    std::function<bool()> hull_solve;
    std::function<void()> hull_end;
    //  friction between hull and water (A 218 1): before the sources of stage s, the velocities of its state in the windows of
    //  the host (hull_vel), the stress over the density from there (tx, ty; hull_friction: into SFA_FC beside the wind)
    std::function<void(int)> hull_fric;
    void hull_vel(lexer*,fdm2D*,const win&) const;
    void si_hull_fric(int s);
    void hull_friction(const std::vector<win>&,int s,const double *tx,const double *ty);
    //  the stage output lv: level and wet flags to b, depth and discharge
    void hull_get(lexer*,fdm2D*,const win&,int lv,double *WL,double *UH,double *VH) const;
    //  ... the discharge UH, VH back, the velocities with it
    void hull_put(const win&,int lv,const double *WL,double *UH,double *VH);
    //  the pressure head pbh and the draft lid of the next stage; hull_head_end: their ghost cells
    void hull_head(const win&,const double *pbh,const double *lid);
    void hull_head_end();
    //  semi-implicit step: the level of the ship pressure with e (en: that of t^n), k and s of sis_hull
    void hull_store(const win&,const double *e,const double *en,const double *k,const double *s);
    void hull_storage(bool on) {hstore=on;}
    //  ... the solution of the first solve (the increment of phi); ds added to s
    void hull_phi(fdm2D*,const win&,double *d) const;
    void hull_shift(const win&,double *ds);
    //  ... the water at the end of the step, before the sweep; the change of the discharge to the cells and the faces
    void hull_get_si(lexer*,fdm2D*,const win&) const;
    void hull_put_si(const win&,const double *WL,double *UH,double *VH);

    //  hydraulic structures (A 238 1, sflow_device_struc.cpp): their laws, the iteration of their discharges and their log
    //  are those of the CPU step (sflow_structures), on the few cells next to them in the memory of the device; struc_log
    //  after the step (the device waited for), t the time of its end
    void struc_ini(lexer*,fdm2D*,ghostcell*);

    //  the explicit step with in- and outflow (B 60): the discharge over the outflow side of the last step (sflow_eta::update:
    //  qoface); false before the first step
    bool outflow(double &q) const;

    //  REEF3D::HYDRO (sflow_device_hydro.cpp): the rates of the step, the sums of the cells (water, evaporation, infiltration,
    //  abstraction [m3], wet cells), the cumulative infiltration; the device is idle
    void hydro_uniform(double r){P.hrr=r;}
    void hydro_field(const double *S,const double *R);
    void hydro_point(int i,int j,double s,double a);
    double hydro_depth(int i,int j) const;
    void hydro_sum(double film,double *v);
    void hydro_pull(double *F);
    void struc_log(lexer*,ghostcell*,double t);

    //  subgrid bathymetry (A 237 1, sflow_device_sub.cpp): the velocity of the edge face at cell n of a side, the water a cell
    //  starts the step with (what it owes from the last one included), the largest level of the run to the host
    bool subgrid() const {return sgh!=nullptr;}
    double sub_edge_u(int side,int n) const;
    double sub_edge_wl(int side,int n) const;
    void sub_pull(fdm2D*);
  private:
    const sflow_subgrid *sgh=nullptr;
    long sgl[3]={0,0,0};     // the levels in the tables
    int dpa() const {return sgh!=nullptr ? SIA_SGD : SFA_DEP;}      // the depth eta + depth = water of the kernels
    long sub_bytes(int a,long w) const;
    void sub_ini(lexer*,fdm2D*);
    void sub_push(lexer*,fdm2D*);
    void sub_step();
    void sub_solve();
    double sgr0=-1.0;        // the first residual of the step
    void sub_ufaces(int E,int L,int En,int Ln);
    std::vector<std::pair<size_t,size_t>> kept() const;      // the bytes of the arrays a checkpoint holds
    int hull=0;              // X 402 2/3
    struct struc_host;       // the structures on the host, their lists of faces and cells
    std::shared_ptr<struc_host> sth;
    void struc_lists(lexer*,fdm2D*);
    long struc_bytes(int w) const;
    void struc_begin();
    void struc_faces();
    void struc_solve();
    int stpred=0;            // the predicted iterations of the solves after the first one of a step
    int smin=0;              // the iterations the next solve makes at least (si_cg)
    bool hstore=false;
    std::vector<double> hfc; // the stress of the wind in the cells of the hulls
    int hpred=0;             // the predicted iterations of the second solve
    int hstg=0;              // the stage of the explicit step
  public:
  private:
    static std::string hydro_unsupported(lexer*,fdm2D*);
    void hydro_begin(lexer*,fdm2D*);
    void hydro_ini(lexer*,fdm2D*);
    long hydro_bytes(int a,long w) const;
    void hydro_sink(int E,int L);
    void hydro_here(bool flip);
    bool hyd=false, hloss=false;    // REEF3D::HYDRO, its losses (also an abstraction)
    int nhx=0;                      // ... the cells of the pipe network
    std::vector<double> har;        // ... the areas of the fluid cells
};

#endif
