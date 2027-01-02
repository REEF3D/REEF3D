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


#ifndef CFD_DEVICE_KERNELS_H_
#define CFD_DEVICE_KERNELS_H_

#include <cmath>

//  The kernels of the CFD device path (N 60), written once and compiled three
//  times (the pattern of nhflow_device_kernels.h):
//
//    - as Metal Shading Language for the Apple GPU: the text below,
//      stringified into cfd_kernel_source and compiled at run time by
//      cfd_device_metal.cpp (N 60 1),
//    - as C++ in namespace cfk32 (sfr = float): the reference device
//      (N 60 2), the same arithmetic in loops on the CPU,
//    - as C++ in namespace cfk64 (sfr = double): the same scheme in double
//      (N 60 3), which gives the numbers of the CPU code.
//
//  The text stays inside the common subset of C++ and MSL: int, sfr, cfk_u8,
//  structs, no long, no double, no library calls but cfk_sqrt, cfk_sin, cfk_cos and cfk_exp
//  (defined per backend), no preprocessor directives, no comments.  A constant that is not exact in single
//  precision comes in the parameters, so that the double device has the
//  CPU's numbers.
//
//  The arrays have the layout of the CPU fields of the rank (lexer imin,
//  jmin, kmin, imax, jmax, kmax: field_base::operator()), all in one block of
//  numbers F with the offsets of cfk_par, the flags of the grid in one block
//  of bytes B.  The ghost cells are the CPU's: the host hands over fields
//  with their ghost cells filled.
//
//  The Godunov convection of the one-step schemes (godunov::start, N 40 5 and
//  6; N 59 0, N 65 0): the same operations in the same order as godunov.cpp.
//    cfk_gslope   one control volume of the extended range (the cells and
//                 two layers around them): the advecting velocity, the
//                 limited slope and the upwind transverse term of the three
//                 directions; N 56: the slopes zero in the air away from the
//                 free surface
//    cfk_gterm    one control volume of the loops (ULOOP, VLOOP, WLOOP, LOOP):
//                 the face states at the half step and the convection term
//  N 59 1, 2 (the momentum carried with the mass flux, term_cons of godunov):
//    cfk_grho     the density of a control volume of the extended range, from
//                 the level set at the start of the mass transport (rho_cv,
//                 heaviside_face of interface_width.h)
//    cfk_grslope  its limited slopes and transverse terms
//    cfk_gtermc   the update u* = (rho u - dt div(m u))/(rho - dt div(m)) of a
//                 control volume: the mass flux with the Godunov state of the
//                 density (N 59 1, and N 59 2 without a level set before the
//                 transport) or with the density of the level set at the half
//                 step of its transport on the face (N 59 2), then the first-
//                 order update, then the advective form, as godunov
//
//  The level set with the scheme of F 35 5 (weno_hj_df_nug::aij with the plain
//  divided differences, X 45 0; N 63 1-3 of the one-step schemes):
//    cfk_lshj     one cell: the advecting velocities of the cell centre
//                 (flux_HJ_CDS2), the upwind WENO5 derivative of the level set
//                 in every direction (hjd5, weno5_nug of weno_nug_func.h, the
//                 WENO-JS weights) and the term -u phi_x - v phi_y - w phi_z;
//                 the coefficient tables of the grid (qfx, cfx, isfx of
//                 weno_nug_func and those of y and z) from the host, 12, 6 and
//                 18 numbers per index
//
//    cfk_lscomb   the stage of the level set that stays on the device
//                 (momentum_rk::ls_rk_stage): phi = ak phi(n) + bk (phi + dt L),
//                 with phi(n) kept by the first stage
//
//  The implicit diffusion of the momentum (idiff2_FS: D 20 2 in 3D, D 22 1 and 2, D 24 0):
//    cfk_djac     one Jacobi sweep of (1/(alpha dt) + L) x = cross terms + x0/(alpha dt)
//                 for one velocity component, the coefficients of idiff2_FS::assemble_u, _v,
//                 _w worked out in the cell (no matrix is stored): the new iterate and the
//                 square of the residual of the old one; with dapp 1 the operator itself,
//                 cross terms - L x (idiff2_FS::apply_u, _v, _w); first 1 (D 22 2): a cut face has the velocity
//                 0 at the surface of the solid, aPHI its level set at the velocity nodes (diff_forced)
//    cfk_mpred    the predictor of the momentum (one-step scheme) into the first iterate of the
//                 diffusion: u(n) + dt (F + convection) [+ dt D], on the device of the rank; pgr 1:
//                 with the pressure gradient, the density of the face from an array of the host,
//                 pgr 2: from the level set in the kernel (cfk_pfr: density_f::roface)
//                 pgr 3: as 2 for the single phase, p = 0 at the free surface (cfk_ggr: pic_gfm_grad)
//                 gacc: an acceleration that is the same in every cell (gravity, W 29), added to F in the
//                 kernel where the host left it out of F
//
//  The projection (pjm_corr with poisson_pcorr, pjm_corr_device.h). These two take the fixed block of
//  bytes of the device (cfd_device::fixed) as B: level 0 of the REEFMG device hierarchy of the solve at its
//  start (rows rP + m rD, right-hand side rF, solution rU as floats, the activity rA as bytes, the place
//  of a cell from rsk, rsi, rhh as in reefmg_device_kernels.h) and three bytes per cell at bM: the faces
//  with a zero normal gradient of the correction, the faces with the correction 0 outside (bit 0 x+, 1 x-,
//  2 y+, 3 y-, 4 z+, 5 z-), and the loops the cell is in (bit 0 LOOP, 1 ULOOP, 2 VLOOP, 3 WLOOP).
//    cfk_prow     one cell: the row of poisson_pcorr from the density of its six faces (the level set, as
//                 density_f::roface) and the right-hand side -div(u*)/(alpha dt), into level 0
//                 pgr 3: the single phase with p = 0 at the free surface (pic_gfm.h; F 41 1, F 81 1): a cell with the
//                 level set below q0 is air, its row 1 x = 0 and not active; a face from the water to the air
//                 has the pressure 0 at the distance theta (q1: its lower limit). The density is that of the water.
//                 cfk_pout and cfk_pvel likewise (cfk_ggr: pic_gfm_grad)
//                 first 1: the right-hand side from aX0 (the volume correction of PIC)
//    cfk_pout     one outflow face of a list (four bytes per cell at bM in the fixed block, cell number g): the value of
//                 the correction beyond the face at aX0, coefficient x value to the right-hand side of the cell
//    cfk_pvel     one cell: p += pcorr, and the correction of the three velocities of the cell,
//                 u -= alpha dt (pcorr(i+1) - pcorr)/(DXP rho_face)
//
//  The relaxation zones of the waves after the projection (iowave::u_relax, v_relax, w_relax;
//  iowave_relax_device.cpp):
//    cfk_vrelax   one cell of the loop of component ipol: the byte of the cell at bM says zone (bit 0 the wave
//                 generation, bit 1 the numerical beach), aPG and aPGR hold the relaxation factors of the
//                 columns (slices), aF the velocity of the wave theory in the cells of the generation zone,
//                 aPHI the level set; q0 psi, q1 epsi of the smoothed step, q2 the ramp, q3 W 50 (pgr 1:
//                 the air of the generation zone of u), q4 Ui (first 1: B 97 1, the beach relaxes u to it)
//                 dapp bit 0: the velocity of the wave theory is not read at aF, the kernel evaluates it as
//                 harmonics (wave_harm, as nhk_wtarget of NHFLOW; iowave::wavegen_precalc_relax): aX0 its 24
//                 constants (0 k, 1 wD, 2 phimean, 3 cos, 4 sin of the direction, 5 pi, 6 2 pi, 7 harmonics,
//                 8-12 E, 13-17 A, 18-22 1/(1 + exp(-2 n k d)), 23 d), aXI k x of the point of the component
//                 in the column in [0, 2 pi) (slice), aYO eta of the wave in the columns (slice), aZP z of
//                 the point by k + mg, ak the phase - omega t + phase0 in [0, 2 pi), dapp bit 1: inside
//                 the time window of the wave
//
//  Boundary faces of a velocity component from a list (cfd_ghost_device.h): six bytes per face at bM, the cell
//  before the face and the number of its type:
//    cfk_gface    one face: the ghost cells beyond it in the field aU from the three cells before it, with the
//                 stride, the bits of the ghost cells to set and the weights of the type (16 numbers from aX0)
//    cfk_gwall    one face (from number i0): the wall law of bcmom in the predictor aYO, - dt |U| u/den with u at aU
//                 (three numbers per type: den, the other component, the side of a floating body: the speed is relative to
//                 the velocities of the points behind the face then)
//                 and den = u+^2 times the size of the cell from the type (two numbers from aX0: den and the other
//                 component along the wall, -1 none); |U| from u and the mean of the other component over its four
//                 points around u, the three velocities at aF, aV, aW
//    cfk_force    one cell of a list (four bytes per cell at bM): the direct forcing of a solid that does not move,
//                 r = w u and u -= r in the field aU with the weights from aX0; r into the list aYO; first 1: of a body
//                 that moves, r = w (u - ub) with its velocities ub from aF
//
//  The k-omega model of the one-step scheme (komega_IM1 with T 12 5: komega_device.h). bM: four bytes per cell in
//  blocks of the size of a field (bit 0-5 of the first: the face x-, x+, y-, y+, z-, z+ without a gradient, bit 6 a
//  solid of the direct forcing, bit 7 a cell of LOOP; the second: bit 0 a cell with a wall law, bit 1 flagsf4 > 0,
//  bit 2 the value beyond the face x- given (discharge inflow);
//  the third and fourth: the cross derivatives next to walls (gradient_momscalar_generic), two bits each)
//    cfk_breini   one cell of a list (four bytes per cell at bM, its number in a box of knox x knoy x knoz cells): a stage
//                 of the reinitialisation of the level set of a floating body, aW = ak aV + bk aU + q0 h L(aU), L that of
//                 reinidisc_f::lval_at with fixed_interface (q1 the tie, q2 psi, q4 below it the sign is 1). aTX, aTY, aTZ:
//                 the rows of the cells in the three directions, 44 numbers each: 0..11 qf, 12..17 cf, 18..35 isf,
//                 36..41 one over the spacings DXP of the cells -3 .. 2, 42 DXN, 43 DXP. Beyond the box: its last cell
//                 (the sides of the grid, zero gradient; within the grid the stencil does not reach them). In
//                 2D the cells inside the body keep their value, as on the host (the cells beside the plane hold 0
//                 there, and fixed_interface takes that for the other side of the surface)
//    cfk_krow     one cell: the row of the equation of k (first 0) or omega (first 1) into eight fields from aRF (the
//                 diagonal, the six neighbours x-, x+, y-, y+, z-, z+, the right-hand side): the convection of
//                 iweno_hj_df_nug, the diffusion with aVI + aED/sigma, the time step, production and destruction
//    cfk_kwall    one cell of the list of the walls (four bytes per cell at bM, three numbers from aX0): the wall
//                 law of k added to its row, or the row of omega replaced by the value at the wall
//    cfk_kjac     one Jacobi sweep of the rows, aXI to aYO; aOUT: the square of the change over that of the value
//    cfk_kdamp    one cell: the lower bound of omega at the free surface (T 36); first 9: k not below 0 (T 45)
//    cfk_kedv     one cell: the eddy viscosity (T 34) into aED, and with the factor of its column into aYO
//    cfk_kcopy    one pair of a list (eight bytes at bM): the value of one cell of the field aU into another
//    cfk_acopy    one entry of a field with its ghost cells (ni of them): aXI to aYO
//
//    cfk_rsum     one column: the sum of aOUT over its cells into the slice aF (the residual of a sweep)
//
//  The velocity into the air of the single phase (cfd_singlephase::air_velocity; cfd_singlephase_device.h). bM: five
//  blocks of bytes of the size of a field: the marks of the faces of u, v, w (1 next to a cell in the water, 2 to 4
//  set by the layers 0 to 2 of the extension, 0 beyond), the fluid cells (1), the layers of the band F 67 (0 closed,
//  1 water, 2 and 3 the band, 12 and 13 the band with a way to the air beyond, 9 the air beyond). aF: the state of
//  the solution (0 the ways are found, 1 the largest velocity in the band, 2 the tolerance, 3 iterations, 4 the
//  residual, 5 solved, 6 the correction is made, 7 passes of cfk_scon); every kernel does nothing once its part is done, so
//  that more of them than needed can be in the queue. aX0, aXI: the first and last cell of the band in a column,
//  aOUT a number per column, aED one per row, aYO the potential
//    cfk_smark    one cell (and the layer before the first): the marks from the level set, the layers at the start
//    cfk_slayer   one cell: layer first of the extension of the three components, and of the band (first < n56)
//    cfk_scol     one column: its part of the band, and the cells of the band next to the air beyond
//    cfk_scon     one column: the cells of the band next to one with a way to the air beyond; aOUT how many
//    cfk_sumax    one column: the largest velocity in the band, the potential 0
//    cfk_ssor     one column: the cells of one colour, aOUT the residual
//    cfk_sgrad    one column: first 0 the largest correction, first 1 u -= grad q
//    cfk_srow     one row: the largest aOUT of its columns
//    cfk_sstate   the state from the rows: first 0 the start, 1 after cfk_scon, 2 cfk_sumax, 3 cfk_ssor, 4 cfk_sgrad
//
//  The particles of PIC (F 81 1; pic_f_device.cpp), in the order of the cells of the grid (without the margin), inside a cell in
//  the order of the host. aX0: four numbers per particle, its place in the cell (0 to 1 in x, y, z) and its volume; aED: six,
//  the column i knoy + j, k, its number in the lists of the host (n/4096, n%4096) and its place in aXI, likewise; aXI: twelve, u, v, w
//  and their gradients, in the order of the last cfk_pmove (the sort leaves them where they are); aYO: four, a displacement and 1 if the host has to
//  do the particle (next to a solid, in the air away from the water, out of the grid). The first particle of a cell: aRF two
//  numbers per column (n/4096, n%4096), aRX knoz+1 numbers per column to be added. The cells and faces collect from the
//  particles around them, so the result is the same in every run. bFLAG: 1 for the cells next to a solid
//    cfk_pmove    one particle: its velocity and gradients (g2p) from aU, aV, aW into aDX, which is the next aXI, and the displacement of a step of q1 seconds
//                 (RK3 as pic_f::move_one); q0 the level set (aPHI) below which the host does it
//    cfk_pshift   one particle: the displacement of the volume correction from aUC, aVC, aWC (at most q0), and in the first
//                 three numbers of aXI (by the particle) the change of the velocity of the water between the two places
//    cfk_pface    one face of component ipol: volume, momentum, lowest and highest velocity of the particles around it, into
//                 four fields from aOUT (pic_f::p2g_sums)
//    cfk_pfrac    one cell of the list aXP (column, k): the sum of the kernel of the water fraction (radius squared aVI) over the
//                 particles within n56 cells, with the mirror images across the walls (pic_f::phi_band)
//    cfk_pdens    one cell: the volume of the particles with the trilinear weights (pic_f::volume_density)
//    cfk_pmobile  one particle: may the redistribution move it (aPHI at least half the kernel radius)? If not, its number (aED + 2) is
//                 -1 - n. 10 in the byte at bBAND: the host has to say
//    cfk_ppair    one particle that may move: the sum of the repulsion of the particles within n56 cells (images too), the radius
//                 squared q0 aVI (pic_f::redist_iter); aYO the displacement with the factor q1, at most a quarter of the spacing, and aDX
//                 the change of its velocity (first three of twelve). Left to the host: the sum itself in aYO
//  The particles of an inflow or of the waves at the boundary stand in the ghost cells, those are with the host. i0, j0 1: no mirror images at
//  the low, the high side of x (cfk_pfrac, cfk_ppair); k0, nk 1: particles in the ghost cells there, whose neighbours are for the host (cfk_ppair)
//  The sort by cells (pic_f::dev_regroup). A byte per particle at bBAND says where it goes: 3 (di+1) + dj+1 for a step of di, dj
//  columns (4: none), 10 for the host, 11 no longer there. A column collects its particles from itself and the eight around it, in
//  the order they have, so those of a cell stay in their order. The sorted set: aSX, aSY as aX0, aED, aTX and aTY as aRF and
//  aRX; aTZ a number per column, how many it has; aWY, aWX: how many leave a column and their list (from the first particle of the
//  column on, counted from it). first 1: and the new particles, behind all others, aRY the first of a column
//    cfk_pgo      one particle: the displacement in aYO to its place, its k and the byte; first 1: plus the change of its velocity (aDX)
//    cfk_pleave   one column: those that leave it
//    cfk_pcount   one column: where its cells start
//    cfk_pput     one column: the cells of its particles in the sorted set, and where each of them was
//    cfk_pcopy    one place of the sorted set: the particle from where it was
//    cfk_pwater   one cell: the water of its particles
//
//  The spacings come from the host in double, one array of differences of the
//  positions and one of widths per direction, for the staggered and for the
//  centred variable (godunov::pos, godunov::width): entry idx + mg holds
//  pos(idx) - pos(idx-1) and width(idx).  In single precision a difference of
//  two coordinates taken on the device would lose the digits of the cell size.

#define CFK_INL inline __attribute__((always_inline))

//  the parameters of a launch as a kernel takes them: a reference here, a
//  reference into the constant address space in the Metal Shading Language
#define CFK_TP const cfk_par &

#define CFD_DEVICE_SOURCE(...)                                               \
    static const char *const cfd_kernel_source = #__VA_ARGS__;               \
    namespace cfk32 { typedef float sfr; typedef unsigned char cfk_u8;       \
                      CFK_INL sfr cfk_sqrt(sfr x){return std::sqrt(x);}      \
                      CFK_INL sfr cfk_sin(sfr x){return std::sin(x);}        \
                      CFK_INL sfr cfk_cos(sfr x){return std::cos(x);}        \
                      CFK_INL sfr cfk_exp(sfr x){return std::exp(x);}        \
                      __VA_ARGS__ }                                          \
    namespace cfk64 { typedef double sfr; typedef unsigned char cfk_u8;      \
                      CFK_INL sfr cfk_sqrt(sfr x){return std::sqrt(x);}      \
                      CFK_INL sfr cfk_sin(sfr x){return std::sin(x);}        \
                      CFK_INL sfr cfk_cos(sfr x){return std::cos(x);}        \
                      CFK_INL sfr cfk_exp(sfr x){return std::exp(x);}        \
                      __VA_ARGS__ }

#define device

CFD_DEVICE_SOURCE(

struct cfk_par
{
    int imin, jmin, kmin;
    int imax, jmax, kmax;
    int si, sj;
    int knox, knoy, knoz;
    int ulast, vlast, wlast;
    int jdir;
    int mg;
    int ipol;
    int i0, j0, k0, ni, nj, nk;
    int n56;
    int aF, aU, aV, aW, aPHI;
    int aSX, aSY, aSZ, aUC, aVC, aWC, aTX, aTY, aTZ;
    int aOUT;
    int aDX, aDY, aDZ, aWX, aWY, aWZ;
    int bFLAG;
    int hls;
    int aRF, aRX, aRY, aRZ, aRTX, aRTY, aRTZ;
    int aPH0, aPHN, aCPH;
    int aNX, aNY, aNZ, aPX, aPY, aPZ;
    int aXP, aYP, aZP;
    int aQX, aQY, aQZ, aCX, aCY, aCZ, aIX, aIY, aIZ;
    int band, bBAND;
    sfr hdt;
    sfr vn56;
    sfr hlf;
    sfr two;
    sfr quarter;
    sfr third;
    sfr psirho;
    sfr f45;
    sfr w1;
    sfr w3;
    sfr pi;
    sfr ipi;
    sfr tiny;
    sfr onep;
    sfr dtu;
    sfr rmin;
    sfr wpsi;
    sfr weps;
    int aRK;
    int first;
    sfr ak;
    sfr bk;
    int aX0, aXI, aYO, aVI, aED, bM;
    int aN0, aN1, aN2, aP0, aP1, aP2;
    int dapp;
    sfr rdt;
    int pgr, aPG, aPGR;
    int rP, rD, rF, rU, rA, rsk, rsi, rhh;
    sfr gacc;
    sfr q0, q1, q2, q3, q4;
};

struct cfk_pair
{
    sfr a;
    sfr b;
};

CFK_INL int cfk_q(CFK_TP P, int i, int j, int k)
{
    return (i-P.imin)*P.si + (j-P.jmin)*P.sj + (k-P.kmin);
}

CFK_INL sfr cfk_abs(sfr x)
{
    return x<0 ? -x : x;
}

CFK_INL sfr cfk_min(sfr x, sfr y)
{
    return y<x ? y : x;
}

CFK_INL sfr cfk_max(sfr x, sfr y)
{
    return x<y ? y : x;
}

CFK_INL int cfk_imax(int x, int y)
{
    return x>y ? x : y;
}

CFK_INL int cfk_imin(int x, int y)
{
    return y<x ? y : x;
}

CFK_INL sfr cfk_mc(CFK_TP P, sfr dl, sfr dr)
{
    if(dl*dr<=0)
    return 0;

    const sfr s = (dl>0) ? 1 : -1;
    return s*cfk_min(cfk_min(P.two*cfk_abs(dl),P.two*cfk_abs(dr)),P.hlf*cfk_abs(dl+dr));
}

CFK_INL cfk_pair cfk_vx(CFK_TP P, const device sfr *u, int q)
{
    cfk_pair r;
    r.a = 0;
    r.b = 0;
    if(P.ipol==1)
    {
    r.a = P.hlf*(u[q]+u[q-P.si]);
    r.b = P.hlf*(u[q]+u[q+P.si]);
    }
    if(P.ipol==2)
    {
    r.a = P.hlf*(u[q-P.si]+u[q-P.si+P.sj]);
    r.b = P.hlf*(u[q]+u[q+P.sj]);
    }
    if(P.ipol==3)
    {
    r.a = P.hlf*(u[q-P.si]+u[q-P.si+1]);
    r.b = P.hlf*(u[q]+u[q+1]);
    }
    if(P.ipol==4)
    {
    r.a = u[q-P.si];
    r.b = u[q];
    }
    return r;
}

CFK_INL cfk_pair cfk_vy(CFK_TP P, const device sfr *v, int q)
{
    cfk_pair r;
    r.a = 0;
    r.b = 0;
    if(P.ipol==1)
    {
    r.a = P.hlf*(v[q-P.sj]+v[q+P.si-P.sj]);
    r.b = P.hlf*(v[q]+v[q+P.si]);
    }
    if(P.ipol==2)
    {
    r.a = P.hlf*(v[q]+v[q-P.sj]);
    r.b = P.hlf*(v[q]+v[q+P.sj]);
    }
    if(P.ipol==3)
    {
    r.a = P.hlf*(v[q-P.sj]+v[q-P.sj+1]);
    r.b = P.hlf*(v[q]+v[q+1]);
    }
    if(P.ipol==4)
    {
    r.a = v[q-P.sj];
    r.b = v[q];
    }
    return r;
}

CFK_INL cfk_pair cfk_vz(CFK_TP P, const device sfr *w, int q)
{
    cfk_pair r;
    r.a = 0;
    r.b = 0;
    if(P.ipol==1)
    {
    r.a = P.hlf*(w[q-1]+w[q+P.si-1]);
    r.b = P.hlf*(w[q]+w[q+P.si]);
    }
    if(P.ipol==2)
    {
    r.a = P.hlf*(w[q-1]+w[q+P.sj-1]);
    r.b = P.hlf*(w[q]+w[q+P.sj]);
    }
    if(P.ipol==3)
    {
    r.a = P.hlf*(w[q]+w[q-1]);
    r.b = P.hlf*(w[q]+w[q+1]);
    }
    if(P.ipol==4)
    {
    r.a = w[q-1];
    r.b = w[q];
    }
    return r;
}

CFK_INL void cfk_gslope(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int kk = P.k0 + g%P.nk;
    const int jj = P.j0 + (g/P.nk)%P.nj;
    const int ii = P.i0 + g/(P.nk*P.nj);
    const int q = cfk_q(P,ii,jj,kk);

    const device sfr *f = F + P.aF;
    const sfr fc = f[q];
    cfk_pair v;

    const sfr xl = (fc-f[q-P.si])/F[P.aDX + ii+P.mg];
    const sfr xr = (f[q+P.si]-fc)/F[P.aDX + ii+1+P.mg];
    v = cfk_vx(P,F+P.aU,q);
    const sfr uc = P.hlf*(v.a+v.b);
    sfr sx = cfk_mc(P,xl,xr);
    const sfr tx = uc*((uc>0) ? xl : xr);

    sfr vc = 0;
    sfr sy = 0;
    sfr ty = 0;
    if(P.jdir==1)
    {
    const sfr yl = (fc-f[q-P.sj])/F[P.aDY + jj+P.mg];
    const sfr yr = (f[q+P.sj]-fc)/F[P.aDY + jj+1+P.mg];
    v = cfk_vy(P,F+P.aV,q);
    vc = P.hlf*(v.a+v.b);
    sy = cfk_mc(P,yl,yr);
    ty = vc*((vc>0) ? yl : yr);
    }

    const sfr zl = (fc-f[q-1])/F[P.aDZ + kk+P.mg];
    const sfr zr = (f[q+1]-fc)/F[P.aDZ + kk+1+P.mg];
    v = cfk_vz(P,F+P.aW,q);
    const sfr wc = P.hlf*(v.a+v.b);
    sfr sz = cfk_mc(P,zl,zr);
    const sfr tz = wc*((wc>0) ? zl : zr);

    if(P.n56!=0)
    {
        const device sfr *phi = F + P.aPHI;
        sfr ph = phi[q];
        if(P.ipol==1)
        ph = P.hlf*(ph+phi[q+P.si]);
        if(P.ipol==2)
        ph = P.hlf*(ph+phi[q+P.sj]);
        if(P.ipol==3)
        ph = P.hlf*(ph+phi[q+1]);

        sfr h = cfk_min(F[P.aWX + ii+P.mg],F[P.aWZ + kk+P.mg]);
        if(P.jdir==1)
        h = cfk_min(h,F[P.aWY + jj+P.mg]);

        if(ph < -P.vn56*h)
        {
        sx = 0;
        sy = 0;
        sz = 0;
        }
    }

    F[P.aUC + q] = uc;
    F[P.aVC + q] = vc;
    F[P.aWC + q] = wc;
    F[P.aSX + q] = sx;
    F[P.aSY + q] = sy;
    F[P.aSZ + q] = sz;
    F[P.aTX + q] = tx;
    F[P.aTY + q] = ty;
    F[P.aTZ + q] = tz;
}

CFK_INL sfr cfk_gstate(CFK_TP P, const device sfr *sf, const device sfr *sl, const device sfr *cv,
                       const device sfr *t1, const device sfr *t2, int qa, int qb, sfr wa, sfr wb, sfr un)
{
    const sfr fa = sf[qa] + (P.hlf*wa - P.hdt*cv[qa])*sl[qa] - P.hdt*(t1[qa]+t2[qa]);
    const sfr fb = sf[qb] - (P.hlf*wb + P.hdt*cv[qb])*sl[qb] - P.hdt*(t1[qb]+t2[qb]);

    if(un>0)
    return fa;

    if(un<0)
    return fb;

    return P.hlf*(fa+fb);
}

CFK_INL int cfk_inloop(CFK_TP P, int i, int j, int k, int q, const device cfk_u8 *B)
{
    if(P.ipol==1 && i>=P.knox-P.ulast)
    return 0;
    if(P.ipol==2 && j>=P.knoy-P.vlast)
    return 0;
    if(P.ipol==3 && k>=P.knoz-P.wlast)
    return 0;
    if(B[P.bFLAG + q]==0)
    return 0;
    return 1;
}

CFK_INL sfr cfk_gterm_val(CFK_TP P, int i, int j, int k, int q, const device sfr *F)
{
    const device sfr *sf = F + P.aF;
    cfk_pair v;
    sfr L = 0;

    {
    v = cfk_vx(P,F+P.aU,q);
    const sfr w = F[P.aWX + i+P.mg];
    const sfr wl = F[P.aWX + i-1+P.mg];
    const sfr wr = F[P.aWX + i+1+P.mg];
    const sfr fe = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,q,q+P.si,w,wr,v.b);
    const sfr fw = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,q-P.si,q,wl,w,v.a);
    L -= P.hlf*(v.a+v.b)*(fe-fw)/w;
    }

    if(P.jdir==1)
    {
    v = cfk_vy(P,F+P.aV,q);
    const sfr w = F[P.aWY + j+P.mg];
    const sfr wl = F[P.aWY + j-1+P.mg];
    const sfr wr = F[P.aWY + j+1+P.mg];
    const sfr fn = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,q,q+P.sj,w,wr,v.b);
    const sfr fs = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,q-P.sj,q,wl,w,v.a);
    L -= P.hlf*(v.a+v.b)*(fn-fs)/w;
    }

    {
    v = cfk_vz(P,F+P.aW,q);
    const sfr w = F[P.aWZ + k+P.mg];
    const sfr wl = F[P.aWZ + k-1+P.mg];
    const sfr wr = F[P.aWZ + k+1+P.mg];
    const sfr ft = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,q,q+1,w,wr,v.b);
    const sfr fb = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,q-1,q,wl,w,v.a);
    L -= P.hlf*(v.a+v.b)*(ft-fb)/w;
    }

    return L;
}

CFK_INL void cfk_gterm(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(cfk_inloop(P,i,j,k,q,B)==0)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    F[P.aOUT + q] = cfk_gterm_val(P,i,j,k,q,F);
}

CFK_INL sfr cfk_iwidth(CFK_TP P, const device sfr *F, const device sfr *f, int i, int j, int k)
{
    if(P.psirho>0)
    return P.psirho;

    const int q = cfk_q(P,i,j,k);
    const sfr dx = F[P.aNX + i+P.mg];
    const sfr dy = F[P.aNY + j+P.mg];
    const sfr dz = F[P.aNZ + k+P.mg];

    const sfr nx = (f[q+P.si]-f[q-P.si])/F[P.aPX + i+P.mg];
    sfr ny = 0;
    if(P.jdir==1)
    ny = (f[q+P.sj]-f[q-P.sj])/F[P.aPY + j+P.mg];
    const sfr nz = (f[q+1]-f[q-1])/F[P.aPZ + k+P.mg];

    const sfr g2 = nx*nx + ny*ny + nz*nz;

    if(g2<P.tiny)
    {
        if(P.jdir==0)
        return P.f45*P.hlf*(dx + dz);

        return P.f45*P.third*(dx + dy + dz);
    }

    const sfr h2 = (nx*nx*dx*dx + ny*ny*dy*dy + nz*nz*dz*dz)/g2;

    return P.f45*cfk_sqrt(h2);
}

CFK_INL sfr cfk_heavi(CFK_TP P, sfr x, sfr e)
{
    if(x>e)
    return 1;

    if(x<-e)
    return 0;

    return P.hlf*(1 + x/e + P.ipi*cfk_sin((P.pi*x)/e));
}

CFK_INL sfr cfk_hface(CFK_TP P, const device sfr *F, const device sfr *f, sfr x, int i, int j, int k, int aa, int bb, int cc)
{
    sfr h = cfk_max(cfk_max(F[P.aNX + i+P.mg],F[P.aNZ + k+P.mg]),cfk_max(F[P.aNX + i+aa+P.mg],F[P.aNZ + k+cc+P.mg]));

    if(P.jdir==1)
    h = cfk_max(h,cfk_max(F[P.aNY + j+P.mg],F[P.aNY + j+bb+P.mg]));

    if(P.psirho>0)
    h = P.psirho/P.f45;

    if(cfk_abs(x) > P.f45*h*P.onep)
    return x>0 ? 1 : 0;

    return cfk_heavi(P,x,P.hlf*(cfk_iwidth(P,F,f,i,j,k) + cfk_iwidth(P,F,f,i+aa,j+bb,k+cc)));
}

CFK_INL sfr cfk_rho(CFK_TP P, sfr H)
{
    return P.w1*H + P.w3*(1-H);
}

CFK_INL sfr cfk_pfr(CFK_TP P, const device sfr *F, int i, int j, int k, int aa, int bb, int cc)
{
    const device sfr *f = F + P.aPHI;
    const int q = cfk_q(P,i,j,k);
    const sfr x = P.hlf*(f[q] + f[q + aa*P.si + bb*P.sj + cc]);

    return cfk_rho(P,cfk_hface(P,F,f,x,i,j,k,aa,bb,cc));
}

CFK_INL void cfk_grho(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int kk = P.k0 + g%P.nk;
    const int jj = P.j0 + (g/P.nk)%P.nj;
    const int ii = P.i0 + g/(P.nk*P.nj);

    const int i = cfk_imin(ii,P.knox);
    const int j = (P.jdir==1) ? cfk_imin(jj,P.knoy) : jj;
    const int k = cfk_imin(kk,P.knoz);

    const int aa = (P.ipol==1) ? 1 : 0;
    const int bb = (P.ipol==2) ? 1 : 0;
    const int cc = (P.ipol==3) ? 1 : 0;

    const device sfr *f = F + P.aPH0;
    const int q = cfk_q(P,i,j,k);
    const sfr x = P.hlf*(f[q] + f[q + aa*P.si + bb*P.sj + cc]);

    F[P.aRF + cfk_q(P,ii,jj,kk)] = cfk_rho(P,cfk_hface(P,F,f,x,i,j,k,aa,bb,cc));
}

CFK_INL void cfk_grslope(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int kk = P.k0 + g%P.nk;
    const int jj = P.j0 + (g/P.nk)%P.nj;
    const int ii = P.i0 + g/(P.nk*P.nj);
    const int q = cfk_q(P,ii,jj,kk);

    sfr rx = 0;
    sfr ry = 0;
    sfr rz = 0;
    sfr rtx = 0;
    sfr rty = 0;
    sfr rtz = 0;

    int inner = 1;
    if(ii==P.i0 || ii==P.i0+P.ni-1 || kk==P.k0 || kk==P.k0+P.nk-1)
    inner = 0;
    if(P.jdir==1 && (jj==P.j0 || jj==P.j0+P.nj-1))
    inner = 0;

    if(inner==1)
    {
        const device sfr *rf = F + P.aRF;
        const sfr rc = rf[q];
        const sfr uc = F[P.aUC + q];
        const sfr vc = F[P.aVC + q];
        const sfr wc = F[P.aWC + q];

        const sfr xl = (rc-rf[q-P.si])/F[P.aDX + ii+P.mg];
        const sfr xr = (rf[q+P.si]-rc)/F[P.aDX + ii+1+P.mg];
        rx = cfk_mc(P,xl,xr);
        rtx = uc*((uc>0) ? xl : xr);

        if(P.jdir==1)
        {
        const sfr yl = (rc-rf[q-P.sj])/F[P.aDY + jj+P.mg];
        const sfr yr = (rf[q+P.sj]-rc)/F[P.aDY + jj+1+P.mg];
        ry = cfk_mc(P,yl,yr);
        rty = vc*((vc>0) ? yl : yr);
        }

        const sfr zl = (rc-rf[q-1])/F[P.aDZ + kk+P.mg];
        const sfr zr = (rf[q+1]-rc)/F[P.aDZ + kk+1+P.mg];
        rz = cfk_mc(P,zl,zr);
        rtz = wc*((wc>0) ? zl : zr);
    }

    F[P.aRX + q] = rx;
    F[P.aRY + q] = ry;
    F[P.aRZ + q] = rz;
    F[P.aRTX + q] = rtx;
    F[P.aRTY + q] = rty;
    F[P.aRTZ + q] = rtz;
}

CFK_INL sfr cfk_phh(CFK_TP P, const device sfr *F, int q)
{
    // hls 2: aPHN is the middle of the transport itself (the full step of N 40 6)
    if(P.hls==2)
    return F[P.aPHN + q];

    return P.hlf*(F[P.aCPH + q] + F[P.aPHN + q]);
}

CFK_INL sfr cfk_hdens(CFK_TP P, const device sfr *F, int d, int ii, int jj, int kk)
{
    const int s = P.ipol-1;
    const int e0 = (s==0) ? 1 : 0;
    const int e1 = (s==1) ? 1 : 0;
    const int e2 = (s==2) ? 1 : 0;
    const int d0 = (d==0) ? 1 : 0;
    const int d1 = (d==1) ? 1 : 0;
    const int d2 = (d==2) ? 1 : 0;
    const device sfr *phi = F + P.aPHN;
    const int q = cfk_q(P,ii,jj,kk);
    const int os = e0*P.si + e1*P.sj + e2;
    const int od = d0*P.si + d1*P.sj + d2;
    sfr x;
    sfr H;

    if(d==s)
    {
        x = cfk_phh(P,F,q+os);
        H = cfk_hface(P,F,phi,x,ii+e0,jj+e1,kk+e2,0,0,0);
    }
    else
    {
        x = P.quarter*(cfk_phh(P,F,q) + cfk_phh(P,F,q+os) + cfk_phh(P,F,q+od) + cfk_phh(P,F,q+os+od));
        H = cfk_hface(P,F,phi,x,ii,jj,kk,e0,e1,e2);
    }

    return cfk_rho(P,H);
}

CFK_INL void cfk_gtermc(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(cfk_inloop(P,i,j,k,q,B)==0)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    const device sfr *sf = F + P.aF;
    const device sfr *rf = F + P.aRF;
    const sfr fq = sf[q];
    const sfr rq = rf[q];
    cfk_pair v;
    sfr Dm = 0;
    sfr Du = 0;
    sfr Dv = 0;
    sfr umin = fq;
    sfr umax = fq;

    {
    v = cfk_vx(P,F+P.aU,q);
    const int qe = q+P.si;
    const int qw = q-P.si;
    const sfr w = F[P.aWX + i+P.mg];
    const sfr wl = F[P.aWX + i-1+P.mg];
    const sfr wr = F[P.aWX + i+1+P.mg];
    const sfr m2 = v.b*((P.hls>0) ? cfk_hdens(P,F,0,i,j,k) : cfk_gstate(P,rf,F+P.aRX,F+P.aUC,F+P.aRTY,F+P.aRTZ,q,qe,w,wr,v.b));
    const sfr m1 = v.a*((P.hls>0) ? cfk_hdens(P,F,0,i-1,j,k) : cfk_gstate(P,rf,F+P.aRX,F+P.aUC,F+P.aRTY,F+P.aRTZ,qw,q,wl,w,v.a));
    Dm += (m2-m1)/w;
    const sfr u2 = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,q,qe,w,wr,v.b);
    const sfr u1 = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,qw,q,wl,w,v.a);
    umin = cfk_min(umin,cfk_min(u1,u2));
    umax = cfk_max(umax,cfk_max(u1,u2));
    Du += (m2*u2 - m1*u1)/w;
    Dv += (v.b-v.a)/w;
    }

    if(P.jdir==1)
    {
    v = cfk_vy(P,F+P.aV,q);
    const int qn = q+P.sj;
    const int qs = q-P.sj;
    const sfr w = F[P.aWY + j+P.mg];
    const sfr wl = F[P.aWY + j-1+P.mg];
    const sfr wr = F[P.aWY + j+1+P.mg];
    const sfr m2 = v.b*((P.hls>0) ? cfk_hdens(P,F,1,i,j,k) : cfk_gstate(P,rf,F+P.aRY,F+P.aVC,F+P.aRTX,F+P.aRTZ,q,qn,w,wr,v.b));
    const sfr m1 = v.a*((P.hls>0) ? cfk_hdens(P,F,1,i,j-1,k) : cfk_gstate(P,rf,F+P.aRY,F+P.aVC,F+P.aRTX,F+P.aRTZ,qs,q,wl,w,v.a));
    Dm += (m2-m1)/w;
    const sfr u2 = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,q,qn,w,wr,v.b);
    const sfr u1 = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,qs,q,wl,w,v.a);
    umin = cfk_min(umin,cfk_min(u1,u2));
    umax = cfk_max(umax,cfk_max(u1,u2));
    Du += (m2*u2 - m1*u1)/w;
    Dv += (v.b-v.a)/w;
    }

    {
    v = cfk_vz(P,F+P.aW,q);
    const int qt = q+1;
    const int qb = q-1;
    const sfr w = F[P.aWZ + k+P.mg];
    const sfr wl = F[P.aWZ + k-1+P.mg];
    const sfr wr = F[P.aWZ + k+1+P.mg];
    const sfr m2 = v.b*((P.hls>0) ? cfk_hdens(P,F,2,i,j,k) : cfk_gstate(P,rf,F+P.aRZ,F+P.aWC,F+P.aRTX,F+P.aRTY,q,qt,w,wr,v.b));
    const sfr m1 = v.a*((P.hls>0) ? cfk_hdens(P,F,2,i,j,k-1) : cfk_gstate(P,rf,F+P.aRZ,F+P.aWC,F+P.aRTX,F+P.aRTY,qb,q,wl,w,v.a));
    Dm += (m2-m1)/w;
    const sfr u2 = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,q,qt,w,wr,v.b);
    const sfr u1 = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,qb,q,wl,w,v.a);
    umin = cfk_min(umin,cfk_min(u1,u2));
    umax = cfk_max(umax,cfk_max(u1,u2));
    Du += (m2*u2 - m1*u1)/w;
    Dv += (v.b-v.a)/w;
    }

    const sfr rnew = rq - P.dtu*(Dm - rq*Dv);

    if(rnew >= P.rmin && rnew >= P.hlf*rq)
    {
        const sfr un = (rq*fq - P.dtu*(Du - rq*fq*Dv))/rnew;

        if(un >= umin && un <= umax)
        {
        F[P.aOUT + q] = (un - fq)/P.dtu;
        return;
        }
    }

    {
        sfr Dm1 = 0;
        sfr Du1 = 0;
        int q2;
        int q1;
        sfr w;

        v = cfk_vx(P,F+P.aU,q);
        q2 = (v.b>=0) ? q : q+P.si;
        q1 = (v.a>=0) ? q-P.si : q;
        w = F[P.aWX + i+P.mg];
        Dm1 += (v.b*rf[q2] - v.a*rf[q1])/w;
        Du1 += (v.b*rf[q2]*sf[q2] - v.a*rf[q1]*sf[q1])/w;

        if(P.jdir==1)
        {
        v = cfk_vy(P,F+P.aV,q);
        q2 = (v.b>=0) ? q : q+P.sj;
        q1 = (v.a>=0) ? q-P.sj : q;
        w = F[P.aWY + j+P.mg];
        Dm1 += (v.b*rf[q2] - v.a*rf[q1])/w;
        Du1 += (v.b*rf[q2]*sf[q2] - v.a*rf[q1]*sf[q1])/w;
        }

        v = cfk_vz(P,F+P.aW,q);
        q2 = (v.b>=0) ? q : q+1;
        q1 = (v.a>=0) ? q-1 : q;
        w = F[P.aWZ + k+P.mg];
        Dm1 += (v.b*rf[q2] - v.a*rf[q1])/w;
        Du1 += (v.b*rf[q2]*sf[q2] - v.a*rf[q1]*sf[q1])/w;

        const sfr rnew1 = rq - P.dtu*(Dm1 - rq*Dv);

        if(rnew1 >= P.rmin)
        {
        F[P.aOUT + q] = ((rq*fq - P.dtu*(Du1 - rq*fq*Dv))/rnew1 - fq)/P.dtu;
        return;
        }
    }

    F[P.aOUT + q] = cfk_gterm_val(P,i,j,k,q,F);
}

CFK_INL sfr cfk_w5(CFK_TP P, const device sfr *qf, const device sfr *cf, const device sfr *isf, int up,
                   sfr q1, sfr q2, sfr q3, sfr q4, sfr q5)
{
    const sfr dq12 = q1 - q2;
    const sfr dq23 = q2 - q3;
    const sfr dq32 = q3 - q2;
    const sfr dq34 = q3 - q4;
    const sfr dq43 = q4 - q3;
    const sfr dq54 = q5 - q4;

    const device sfr *s1 = isf + 3*up;
    const device sfr *s2 = isf + 3*(up+1);
    const device sfr *s3 = isf + 3*(up+2);
    const sfr is1 = s1[0]*dq54*dq54 + s1[1]*(dq54)*(dq34) + s1[2]*dq34*dq34;
    const sfr is2 = s2[0]*dq23*dq23 + s2[1]*(dq43)*(dq23) + s2[2]*dq43*dq43;
    const sfr is3 = s3[0]*dq12*dq12 + s3[1]*(dq32)*(dq12) + s3[2]*dq32*dq32;

    const sfr c1 = cf[up];
    const sfr c2 = cf[up+1];
    const sfr c3 = cf[up+2];

    const sfr is1p = is1 + P.wpsi;
    const sfr is2p = is2 + P.wpsi;
    const sfr is3p = is3 + P.wpsi;
    const sfr a1 = is1p*is1p;
    const sfr a2 = is2p*is2p;
    const sfr a3 = is3p*is3p;
    const sfr sum = c1/a1 + c2/a2 + c3/a3;
    const sfr w1 = c1/(P.weps + a1*sum);
    const sfr w2 = c2/(P.weps + a2*sum);
    const sfr w3 = c3/(P.weps + a3*sum);

    if(up==0)
    return w1*(q4 + qf[0]*(q3-q4) - qf[1]*(q5-q4))

         + w2*(q3 + qf[2]*(q4-q3) - qf[3]*(q2-q3))

         + w3*(q2 + qf[4]*(q1-q2) + qf[5]*(q3-q2));

    return w1*(q4 + qf[6]*(q3-q4) + qf[7]*(q5-q4))

         + w2*(q3 + qf[8]*(q2-q3) - qf[9]*(q4-q3))

         + w3*(q2 + qf[10]*(q3-q2) - qf[11]*(q1-q2));
}

CFK_INL sfr cfk_hjd5(CFK_TP P, const device sfr *f, int st, const device sfr *D, sfr advec,
                     const device sfr *qf, const device sfr *cf, const device sfr *isf)
{
    if(advec>0)
    return cfk_w5(P,qf,cf,isf,0,
                  (f[-2*st]-f[-3*st])/D[-3], (f[-st]-f[-2*st])/D[-2], (f[0]-f[-st])/D[-1],
                  (f[st]-f[0])/D[0], (f[2*st]-f[st])/D[1]);

    if(advec<0)
    return cfk_w5(P,qf,cf,isf,3,
                  (f[-st]-f[-2*st])/D[-2], (f[0]-f[-st])/D[-1], (f[st]-f[0])/D[0],
                  (f[2*st]-f[st])/D[1], (f[3*st]-f[2*st])/D[2]);

    return 0;
}

CFK_INL void cfk_lshj(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    int inside = 1;
    if(B[P.bFLAG + q]==0)
    inside = 0;
    if(P.band==1 && B[P.bBAND + q]==0)
    inside = 0;

    if(inside==0)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    const device sfr *f = F + P.aF + q;
    const device sfr *u = F + P.aU;
    const device sfr *v = F + P.aV;
    const device sfr *w = F + P.aW;

    const sfr iadvec = P.hlf*(u[q] + u[q-P.si]);
    const sfr kadvec = P.hlf*(w[q] + w[q-1]);

    sfr L = -iadvec*cfk_hjd5(P,f,P.si,F + P.aXP + i+P.mg,iadvec,F + P.aQX + 12*(i+P.mg),F + P.aCX + 6*(i+P.mg),F + P.aIX + 18*(i+P.mg));

    if(P.jdir==1)
    {
    const sfr jadvec = P.hlf*(v[q] + v[q-P.sj]);
    L -= jadvec*cfk_hjd5(P,f,P.sj,F + P.aYP + j+P.mg,jadvec,F + P.aQY + 12*(j+P.mg),F + P.aCY + 6*(j+P.mg),F + P.aIY + 18*(j+P.mg));
    }

    L -= kadvec*cfk_hjd5(P,f,1,F + P.aZP + k+P.mg,kadvec,F + P.aQZ + 12*(k+P.mg),F + P.aCZ + 6*(k+P.mg),F + P.aIZ + 18*(k+P.mg));

    F[P.aOUT + q] = L;
}


CFK_INL void cfk_lscomb(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(B[P.bFLAG + q]==0)
    return;

    const sfr f = F[P.aF + q];

    if(P.first==1)
    F[P.aRK + q] = f;

    F[P.aF + q] = P.ak*F[P.aRK + q] + P.bk*(f + P.dtu*F[P.aOUT + q]);
}


CFK_INL sfr cfk_gth(CFK_TP P, sfr fin, sfr fout)
{
    return cfk_max(P.q1,fin/(fin-fout));
}

CFK_INL sfr cfk_ggr(CFK_TP P, sfr f0, sfr f1, sfr p0, sfr p1)
{
    if(f0>=P.q0 && f1>=P.q0)
    return p1-p0;

    if(f0>=P.q0)
    return -p0/cfk_gth(P,f0,f1);

    if(f1>=P.q0)
    return p1/cfk_gth(P,f1,f0);

    return 0;
}

CFK_INL sfr cfk_pfg(CFK_TP P, const device sfr *F, int i, int j, int k, int aa, int bb, int cc)
{
    if(P.pgr==3)
    return P.w1;

    return cfk_pfr(P,F,i,j,k,aa,bb,cc);
}

// the predictor of the momentum of the one-step scheme for component ipol: x0 = u(n) + dt (F + C)
// [+ dt D], F the terms of the host, C the convection the Godunov kernels left in OUT, D (first 1)
// the explicit diffusion of the step before (momentum_rk::imex_pre); u(n) where the loop does not
// update, as momentum_rk leaves the velocity there. pgr 1: F of the host is without the pressure
// gradient and the kernel takes it off, (p(+1) - p)/(DXP rho_face) with the pressure in PG and the
// density of the face of the component in PGR (pjm_corr::upgrad, vpgrad, wpgrad)
CFK_INL void cfk_mpred(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    const sfr un = F[P.aU + q];

    if(cfk_inloop(P,i,j,k,q,B)==0)
    {
    F[P.aX0 + q] = un;
    return;
    }

    sfr f = F[P.aF + q] + P.gacc;

    if(P.pgr>0)
    {
    int sd = 1;
    int oPd = P.aP2 + k;
    int aa = 0;
    int bb = 0;
    int cc = 1;

    if(P.ipol==1)
    {
    sd = P.si;
    oPd = P.aP0 + i;
    aa = 1;
    cc = 0;
    }

    if(P.ipol==2)
    {
    sd = P.sj;
    oPd = P.aP1 + j;
    bb = 1;
    cc = 0;
    }

    sfr rf = 0;

    if(P.pgr>=2)
    rf = cfk_pfg(P,F,i,j,k,aa,bb,cc);
    else
    rf = F[P.aPGR + q];

    if(P.pgr==3)
    f = f - cfk_ggr(P,F[P.aPHI + q],F[P.aPHI + q + sd],F[P.aPG + q],F[P.aPG + q + sd])/(F[oPd + P.mg]*rf);
    else
    f = f - (F[P.aPG + q + sd] - F[P.aPG + q])/(F[oPd + P.mg]*rf);
    }

    sfr x = un + P.dtu*(f + F[P.aOUT + q]);

    if(P.first==1)
    x = x + P.dtu*(P.ak*F[P.aRK + q]);

    F[P.aX0 + q] = x;
}

CFK_INL sfr cfk_dnu(CFK_TP P, const device sfr *F, int q)
{
    return F[P.aVI + q] + F[P.aED + q];
}

CFK_INL sfr cfk_dwall(sfr h0, sfr hn)
{
    sfr h = h0;

    if(h<0)
    h = 0;

    if(10*h<=h-hn)
    return 10;

    return (h-hn)/h;
}

CFK_INL void cfk_djac(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    const int m = B[P.bM + q];

    if(m<128)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    const sfr x = F[P.aXI + q];

    if((m/64)%2==1)
    {
    F[P.aYO + q] = (P.dapp==1) ? -x : 0;
    F[P.aOUT + q] = x*x;
    return;
    }

    // the direction of the component (d) and the two across (1, 2): strides, spacings, the velocities
    // of the cross terms, the bits of the cut faces
    int sd = 1, s1 = P.si, s2 = P.sj;
    int aT1 = P.aU, aT2 = P.aV;
    int bd = 16, b1 = 1, b2 = 4;
    int oNd = P.aN2 + k, oPd = P.aP2 + k, oN1 = P.aN0 + i, oP1 = P.aP0 + i, oN2 = P.aN1 + j, oP2 = P.aP1 + j;

    if(P.ipol==1)
    {
    sd = P.si; s1 = P.sj; s2 = 1;
    aT1 = P.aV; aT2 = P.aW;
    bd = 1; b1 = 4; b2 = 16;
    oNd = P.aN0 + i; oPd = P.aP0 + i; oN1 = P.aN1 + j; oP1 = P.aP1 + j; oN2 = P.aN2 + k; oP2 = P.aP2 + k;
    }

    if(P.ipol==2)
    {
    sd = P.sj; s1 = P.si; s2 = 1;
    aT1 = P.aU; aT2 = P.aW;
    bd = 4; b1 = 1; b2 = 16;
    oNd = P.aN1 + j; oPd = P.aP1 + j; oN1 = P.aN0 + i; oP1 = P.aP0 + i; oN2 = P.aN2 + k; oP2 = P.aP2 + k;
    }

    oNd += P.mg; oPd += P.mg; oN1 += P.mg; oP1 += P.mg; oN2 += P.mg; oP2 += P.mg;

    const sfr nu0 = cfk_dnu(P,F,q);
    const sfr nud = cfk_dnu(P,F,q+sd);

    const sfr adp = P.two*nud/(F[oNd+1]*F[oPd]);
    const sfr adm = P.two*nu0/(F[oNd]*F[oPd]);

    const sfr n1p = P.quarter*(nu0 + nud + cfk_dnu(P,F,q+s1) + cfk_dnu(P,F,q+sd+s1));
    const sfr n1m = P.quarter*(cfk_dnu(P,F,q-s1) + cfk_dnu(P,F,q+sd-s1) + nu0 + nud);
    const sfr n2p = P.quarter*(nu0 + nud + cfk_dnu(P,F,q+s2) + cfk_dnu(P,F,q+sd+s2));
    const sfr n2m = P.quarter*(cfk_dnu(P,F,q-s2) + cfk_dnu(P,F,q+sd-s2) + nu0 + nud);

    const sfr a1p = n1p/(F[oP1]*F[oN1]);
    const sfr a1m = n1m/(F[oP1-1]*F[oN1]);
    const sfr a2p = n2p/(F[oP2]*F[oN2]);
    const sfr a2m = n2m/(F[oP2-1]*F[oN2]);

    const device sfr *T1 = F + aT1 + q;
    const device sfr *T2 = F + aT2 + q;

    const sfr cross = ((T1[sd]-T1[0])*n1p - (T1[sd-s1]-T1[-s1])*n1m)/(F[oPd]*F[oN1])
                    + ((T2[sd]-T2[0])*n2p - (T2[sd-s2]-T2[-s2])*n2m)/(F[oPd]*F[oN2]);

    const device sfr *X = F + P.aXI + q;

    // the operator at x (idiff2_FS::apply_u, _v, _w: the residual of the system with x0 = x, in which
    // the terms with 1/dt cancel): the cross terms and the differences to the neighbours, so that
    // single precision keeps the digits of the differences
    sfr w = 0;

    if(P.first==1 && m%64!=0)
    {
    const device sfr *H = F + P.aPHI + q;

    if((m/bd)%2==1)     w += adm*cfk_dwall(H[0],H[-sd]);
    if((m/(2*bd))%2==1) w += adp*cfk_dwall(H[0],H[sd]);
    if((m/b1)%2==1)     w += a1m*cfk_dwall(H[0],H[-s1]);
    if((m/(2*b1))%2==1) w += a1p*cfk_dwall(H[0],H[s1]);
    if((m/b2)%2==1)     w += a2m*cfk_dwall(H[0],H[-s2]);
    if((m/(2*b2))%2==1) w += a2p*cfk_dwall(H[0],H[s2]);
    }

    if(P.dapp==1)
    {
    sfr d = -w*x;

    if((m/bd)%2==0)     d += adm*(X[-sd]-x);
    if((m/(2*bd))%2==0) d += adp*(X[sd]-x);
    if((m/b1)%2==0)     d += a1m*(X[-s1]-x);
    if((m/(2*b1))%2==0) d += a1p*(X[s1]-x);
    if((m/b2)%2==0)     d += a2m*(X[-s2]-x);
    if((m/(2*b2))%2==0) d += a2p*(X[s2]-x);

    F[P.aYO + q] = cross + d;
    return;
    }

    const sfr rhs = cross + P.rdt*F[P.aX0 + q];

    // a face cut by a wall or a body (D 22 1) leaves the matrix
    sfr p = P.rdt + w;
    sfr s = 0;

    if((m/bd)%2==0)     { p += adm; s += adm*X[-sd]; }
    if((m/(2*bd))%2==0) { p += adp; s += adp*X[sd]; }
    if((m/b1)%2==0)     { p += a1m; s += a1m*X[-s1]; }
    if((m/(2*b1))%2==0) { p += a1p; s += a1p*X[s1]; }
    if((m/b2)%2==0)     { p += a2m; s += a2m*X[-s2]; }
    if((m/(2*b2))%2==0) { p += a2p; s += a2p*X[s2]; }

    const sfr r = rhs - (p*x - s);

    F[P.aYO + q] = x + r/p;
    F[P.aOUT + q] = r*r;
}


CFK_INL int cfk_prm(CFK_TP P, int i, int j, int k)
{
    return k*P.rsk + (i+1)*P.rsi + ((i+j)&1)*P.rhh + ((j+1)>>1);
}

CFK_INL void cfk_prow(CFK_TP P, int g, device sfr *F, device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);
    const int r = cfk_prm(P,i,j,k);

    device float *G = (device float*)(B);
    device cfk_u8 *A = B + P.rA;

    const int mn = B[P.bM + 3*g];
    const int md = B[P.bM + 3*g + 1];
    const int mc = B[P.bM + 3*g + 2];

    const device sfr *f = F + P.aPHI + q;
    const int wet = (P.pgr==3 && f[0]<P.q0) ? 0 : 1;

    if((mc&1)==0 || wet==0)
    {
    G[P.rP + r] = 1;
    for(int m=1; m<7; ++m)
    G[P.rP + m*P.rD + r] = 0;
    G[P.rF + r] = 0;
    A[r] = 0;
    return;
    }

    const sfr dxn = F[P.aN0 + i+P.mg];
    const sfr dyn = F[P.aN1 + j+P.mg];
    const sfr dzn = F[P.aN2 + k+P.mg];

    sfr c[6];
    c[0] = 1/(cfk_pfg(P,F,i,j,k,1,0,0)*F[P.aP0 + i+P.mg]*dxn);
    c[1] = 1/(cfk_pfg(P,F,i,j,k,-1,0,0)*F[P.aP0 + i-1+P.mg]*dxn);
    c[2] = 1/(cfk_pfg(P,F,i,j,k,0,1,0)*F[P.aP1 + j+P.mg]*dyn);
    c[3] = 1/(cfk_pfg(P,F,i,j,k,0,-1,0)*F[P.aP1 + j-1+P.mg]*dyn);
    c[4] = 1/(cfk_pfg(P,F,i,j,k,0,0,1)*F[P.aP2 + k+P.mg]*dzn);
    c[5] = 1/(cfk_pfg(P,F,i,j,k,0,0,-1)*F[P.aP2 + k-1+P.mg]*dzn);

    // closed solids and bed (D 32, D 1 2): the open fraction of the faces to the cells of the domain
    const device sfr *ax = F + P.aSX + q;
    const device sfr *ay = F + P.aSY + q;
    const device sfr *az = F + P.aSZ + q;

    if(P.dapp==1)
    {
    sfr o[6];
    o[0] = ax[0];
    o[1] = ax[-P.si];
    o[2] = ay[0];
    o[3] = ay[-P.sj];
    o[4] = az[0];
    o[5] = az[-1];
    int open = 0;

        for(int m=0; m<6; ++m)
        if((((mn|md)>>m)&1)==0)
        {
        c[m] = c[m]*o[m];

        if(o[m]>0)
        open = 1;
        }

        // no open face to a cell of the domain: the row 1 x = 0
        if(open==0)
        {
        G[P.rP + r] = 1;
        for(int m=1; m<7; ++m)
        G[P.rP + m*P.rD + r] = 0;
        G[P.rF + r] = 0;
        A[r] = 0;
        return;
        }
    }

    sfr d = c[0] + c[1] + c[2] + c[3] + c[4] + c[5];

    for(int m=0; m<6; ++m)
    {
        if(((mn>>m)&1)==1)
        {
        d = d - c[m];
        c[m] = 0;
        }

        if(((md>>m)&1)==1)
        c[m] = 0;

        if(P.pgr==3 && ((mn>>m)&1)==0 && ((md>>m)&1)==0)
        {
        const int s0 = (m<2) ? P.si : ((m<4) ? P.sj : 1);
        const sfr f1 = f[(m%2==0) ? s0 : -s0];

        if(f1<P.q0)
        {
        d = d + c[m]*(1/cfk_gth(P,f[0],f1) - 1);
        c[m] = 0;
        }
        }
    }

    G[P.rP + r] = float(d);
    for(int m=0; m<6; ++m)
    G[P.rP + (m+1)*P.rD + r] = float(-c[m]);

    A[r] = 1;

    if(P.first==1)
    {
    G[P.rF + r] = float(F[P.aX0 + q]);
    return;
    }

    if(P.dapp==1)
    {
    const sfr da = (ax[0]*F[P.aU + q] - ax[-P.si]*F[P.aU + q-P.si])/dxn + (ay[0]*F[P.aV + q] - ay[-P.sj]*F[P.aV + q-P.sj])/dyn
                 + (az[0]*F[P.aW + q] - az[-1]*F[P.aW + q-1])/dzn;

    G[P.rF + r] = float(-da*P.rdt);
    return;
    }

    const sfr dv = (F[P.aU + q] - F[P.aU + q-P.si])/dxn + (F[P.aV + q] - F[P.aV + q-P.sj])/dyn + (F[P.aW + q] - F[P.aW + q-1])/dzn;

    G[P.rF + r] = float(-dv*P.rdt);
}

CFK_INL void cfk_pout(CFK_TP P, int m, device sfr *F, device cfk_u8 *B)
{
    const int o = P.bM + 4*m;
    const int g = B[o] + 256*(B[o+1] + 256*(B[o+2] + 256*B[o+3]));
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);

    if(P.pgr==3 && F[P.aPHI + cfk_q(P,i,j,k)]<P.q0)
    return;

    device float *G = (device float*)(B);
    const sfr c = 1/(cfk_pfg(P,F,i,j,k,1,0,0)*F[P.aP0 + i+P.mg]*F[P.aN0 + i+P.mg]);
    const int r = P.rF + cfk_prm(P,i,j,k);

    G[r] = float(G[r] + c*F[P.aX0 + m]);
}

CFK_INL void cfk_pvel(CFK_TP P, int g, device sfr *F, device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    const device float *G = (const device float*)(B);
    const int mc = B[P.bM + 3*g + 2];
    const device sfr *f = F + P.aPHI + q;

    sfr pc = 0;

    if((mc&1)==1)
    {
    pc = G[P.rU + cfk_prm(P,i,j,k)];

    if(P.pgr==3 && f[0]<P.q0)
    {
    pc = 0;
    F[P.aPG + q] = 0;
    }
    else
    F[P.aPG + q] = F[P.aPG + q] + pc;
    }

    // (a closed face, D 32, D 1 2: 0)
    if((mc&2)==2 && P.dapp==1 && F[P.aSX + q]<=0)
    F[P.aU + q] = 0;
    else
    if((mc&2)==2)
    {
    const sfr pe = G[P.rU + cfk_prm(P,i+1,j,k)];
    F[P.aU + q] = F[P.aU + q] - P.dtu*((P.pgr==3) ? cfk_ggr(P,f[0],f[P.si],pc,pe) : pe-pc)/(F[P.aP0 + i+P.mg]*cfk_pfg(P,F,i,j,k,1,0,0));
    }

    if((mc&4)==4 && P.dapp==1 && F[P.aSY + q]<=0)
    F[P.aV + q] = 0;
    else
    if((mc&4)==4)
    {
    const sfr pe = G[P.rU + cfk_prm(P,i,j+1,k)];
    F[P.aV + q] = F[P.aV + q] - P.dtu*((P.pgr==3) ? cfk_ggr(P,f[0],f[P.sj],pc,pe) : pe-pc)/(F[P.aP1 + j+P.mg]*cfk_pfg(P,F,i,j,k,0,1,0));
    }

    if((mc&8)==8 && P.dapp==1 && F[P.aSZ + q]<=0)
    F[P.aW + q] = 0;
    else
    if((mc&8)==8)
    {
    const sfr pe = G[P.rU + cfk_prm(P,i,j,k+1)];
    F[P.aW + q] = F[P.aW + q] - P.dtu*((P.pgr==3) ? cfk_ggr(P,f[0],f[1],pc,pe) : pe-pc)/(F[P.aP2 + k+P.mg]*cfk_pfg(P,F,i,j,k,0,0,1));
    }
}

CFK_INL void cfk_vrelax(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);
    const int m = B[P.bM + q];

    if(m==0)
    return;

    int sd = 1;

    if(P.ipol==1)
    sd = P.si;

    if(P.ipol==2)
    sd = P.sj;

    const int ij = (i-P.imin)*P.jmax + (j-P.jmin);
    const sfr ph = P.hlf*(F[P.aPHI + q] + F[P.aPHI + q + sd]);

    sfr H = 1;

    if(ph<-P.q1)
    H = 0;

    if(ph>=-P.q1 && ph<-P.q0)
    H = P.hlf*(1 + ph/P.q1 + P.ipi*cfk_sin((P.pi*ph)/P.q1));

    sfr u = F[P.aU + q];

    if((m&1)==1)
    {
    const sfr rw = F[P.aPG + ij];
    sfr tg = 0;

    if((P.dapp&1)==0)
    tg = F[P.aF + q];

    if((P.dapp&1)==1)
    {
    sfr e = F[P.aYO + ij];

    if(P.ipol==1)
    e = P.hlf*(e + F[P.aYO + ij + P.jmax]);

    if(P.ipol==2)
    e = P.hlf*(e + F[P.aYO + ij + 1]);

    const sfr zl = F[P.aZP + k + P.mg];
    const sfr fs = e + F[P.aX0 + 2];
    sfr zc = e;

    if(zl<=fs)
    zc = zl - F[P.aX0 + 2];

    if(zl<=fs+P.q1)
    {
    if(zc<-F[P.aX0 + 1])
    zc = -F[P.aX0 + 1];

    sfr th = F[P.aXI + ij] + P.ak;

    if(th>F[P.aX0 + 5])
    th = th - F[P.aX0 + 6];
    if(th>F[P.aX0 + 5])
    th = th - F[P.aX0 + 6];

    const sfr c1 = cfk_cos(th);
    const sfr s1 = cfk_sin(th);
    const sfr kh = F[P.aX0]*(F[P.aX0 + 23] + zc);
    const sfr e1 = cfk_exp(F[P.aX0]*zc);
    const sfr m1 = cfk_exp(-(kh+kh));

    sfr cn = c1;
    sfr sn = s1;
    sfr cm = 1;
    sfr sm = 0;
    sfr en = e1;
    sfr mn = m1;
    sfr uh = 0;
    sfr ww = 0;
    const int nh = int(F[P.aX0 + 7] + P.hlf);

    for(int n=0; n<nh; ++n)
    {
    uh = uh + F[P.aX0 + 13 + n]*((en*(1+mn))*F[P.aX0 + 18 + n])*cn;
    ww = ww + F[P.aX0 + 13 + n]*((en*(1-mn))*F[P.aX0 + 18 + n])*sn;

    const sfr cx = (c1+c1)*cn - cm;
    const sfr sx = (c1+c1)*sn - sm;
    cm = cn;
    sm = sn;
    cn = cx;
    sn = sx;
    en = en*e1;
    mn = mn*m1;
    }

    if((P.dapp&2)==0)
    {
    uh = 0;
    ww = 0;
    }

    if(P.ipol==1)
    tg = F[P.aX0 + 3]*uh + P.q4;

    if(P.ipol==2)
    tg = F[P.aX0 + 4]*uh;

    if(P.ipol==3)
    tg = ww;
    }
    }

    u = (1-rw)*P.q2*tg*H + rw*H*u + (1-H)*u;

    if(P.pgr==1)
    u = u + ((1-rw)*P.q2*P.q3*(1-H) + rw*(1-H)*P.q3);
    }

    if((m&2)==2)
    {
    const sfr rn = F[P.aPGR + ij];

    if(P.first==1)
    u = rn*u + (1-rn)*P.q2*P.q4*H;
    else
    u = rn*u;
    }

    F[P.aU + q] = u;
}

CFK_INL void cfk_gface(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int o = P.bM + 6*g;
    const int q = B[o] + 256*(B[o+1] + 256*(B[o+2] + 256*B[o+3]));
    const int t = P.aX0 + 16*(B[o+4] + 256*B[o+5]);
    const int s = int(F[t]);
    const int m = int(F[t+1]);

    device sfr *X = F + P.aU + q;

    const sfr a = X[0];
    const sfr b = X[-s];
    const sfr c = X[-2*s];

    if(m%2==1)
    X[s] = F[t+4]*c + F[t+3]*b + F[t+2]*a;

    if((m/2)%2==1)
    X[2*s] = F[t+7]*c + F[t+6]*b + F[t+5]*a;

    if((m/4)%2==1)
    X[3*s] = F[t+10]*c + F[t+9]*b + F[t+8]*a;
}

CFK_INL void cfk_gwall(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int o = P.bM + 6*(g + P.i0);
    const int q = B[o] + 256*(B[o+1] + 256*(B[o+2] + 256*B[o+3]));
    const int t = P.aX0 + 3*(B[o+4] + 256*B[o+5]);
    const sfr den = F[t];
    const sfr od = F[t+1];
    const int cs = int(F[t+2] + P.hlf);
    const int sb = cs==1 ? -P.si : (cs==4 ? P.si : (cs==2 ? P.sj : (cs==3 ? -P.sj : (cs==5 ? -1 : 1))));
    sfr u = F[P.aU + q];

    if(cs>0)
    u = u - F[P.aU + q + sb];

    sfr s = u<0 ? -u : u;

    if(od>=0)
    {
    const int d = int(od + P.hlf);
    const int sd = d==0 ? P.si : (d==1 ? P.sj : 1);
    const int sc = P.ipol==1 ? P.si : (P.ipol==2 ? P.sj : 1);
    const int a = (d==0 ? P.aF : (d==1 ? P.aV : P.aW)) + q;
    sfr v = P.quarter*(F[a] + F[a-sd] + F[a+sc] + F[a+sc-sd]);

    if(cs>0)
    v = v - P.quarter*(F[a+sb] + F[a+sb-sd] + F[a+sb+sc] + F[a+sb+sc-sd]);

    s = cfk_sqrt(u*u + v*v);
    }

    F[P.aYO + q] = F[P.aYO + q] - P.dtu*((s*u)/den);
}

CFK_INL void cfk_force(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int o = P.bM + 4*g;
    const int q = P.aU + B[o] + 256*(B[o+1] + 256*(B[o+2] + 256*B[o+3]));
    sfr r = F[P.aX0 + g]*F[q];

    if(P.first==1)
    r = F[P.aX0 + g]*(F[q] - F[P.aF + g]);

    F[P.aYO + g] = r;
    F[q] = F[q] - r;
}

CFK_INL sfr cfk_bweno(CFK_TP P, const device sfr *T, int r, sfr q1, sfr q2, sfr q3, sfr q4, sfr q5)
{
    const sfr dq12 = q1 - q2;
    const sfr dq23 = q2 - q3;
    const sfr dq32 = q3 - q2;
    const sfr dq34 = q3 - q4;
    const sfr dq43 = q4 - q3;
    const sfr dq54 = q5 - q4;

    const int s = 18 + 3*r;
    const sfr is1 = T[s]  *dq54*dq54 + T[s+1]*dq54*dq34 + T[s+2]*dq34*dq34;
    const sfr is2 = T[s+3]*dq23*dq23 + T[s+4]*dq43*dq23 + T[s+5]*dq43*dq43;
    const sfr is3 = T[s+6]*dq12*dq12 + T[s+7]*dq32*dq12 + T[s+8]*dq32*dq32;

    const sfr a1 = (is1+P.q2)*(is1+P.q2);
    const sfr a2 = (is2+P.q2)*(is2+P.q2);
    const sfr a3 = (is3+P.q2)*(is3+P.q2);
    const sfr b1 = T[12+r]/a1;
    const sfr b2 = T[13+r]/a2;
    const sfr b3 = T[14+r]/a3;
    const sfr sum = b1 + b2 + b3;

    const int m = 2*r;

    if(r==0)
    return (b1*(q4 + T[m]  *(q3-q4) - T[m+1]*(q5-q4))
          + b2*(q3 + T[m+2]*(q4-q3) - T[m+3]*(q2-q3))
          + b3*(q2 + T[m+4]*(q1-q2) + T[m+5]*(q3-q2)))/sum;

    return (b1*(q4 + T[m]  *(q3-q4) + T[m+1]*(q5-q4))
          + b2*(q3 + T[m+2]*(q2-q3) - T[m+3]*(q4-q3))
          + b3*(q2 + T[m+4]*(q3-q2) - T[m+5]*(q1-q2)))/sum;
}

CFK_INL sfr cfk_bdir(CFK_TP P, const device sfr *f, const device sfr *T, int c, int n, int st, sfr sg)
{
    const sfr v0 = f[(cfk_imax(c-3,0)-c)*st];
    const sfr v1 = f[(cfk_imax(c-2,0)-c)*st];
    const sfr v2 = f[(cfk_imax(c-1,0)-c)*st];
    const sfr v3 = f[0];
    const sfr v4 = f[(cfk_imin(c+1,n-1)-c)*st];
    const sfr v5 = f[(cfk_imin(c+2,n-1)-c)*st];
    const sfr v6 = f[(cfk_imin(c+3,n-1)-c)*st];

    const sfr d0 = (v1-v0)*T[36];
    const sfr d1 = (v2-v1)*T[37];
    const sfr d2 = (v3-v2)*T[38];
    const sfr d3 = (v4-v3)*T[39];
    const sfr d4 = (v5-v4)*T[40];
    const sfr d5 = (v6-v5)*T[41];

    const sfr xmin  = cfk_abs(d2)<P.q1 ? 0 : d2*sg;
    const sfr xplus = cfk_abs(d3)<P.q1 ? 0 : d3*sg;

    if(xmin>0 && xplus>-xmin)
    return cfk_bweno(P,T,0,d0,d1,d2,d3,d4);

    if(xplus<0 && xmin<-xplus)
    return cfk_bweno(P,T,3,d1,d2,d3,d4,d5);

    return 0;
}

CFK_INL void cfk_breini(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int o = P.bM + 4*g;
    const int q = B[o] + 256*(B[o+1] + 256*(B[o+2] + 256*B[o+3]));
    const int i = q/P.si;
    const int j = (q/P.sj)%P.knoy;
    const int k = q%P.sj;
    const device sfr *f = F + P.aU + q;
    const sfr v = f[0];

    const int a0 = v>=0 ? 1 : 0;
    int same = 1;

    if((f[(cfk_imax(i-1,0)-i)*P.si]>=0 ? 1 : 0)!=a0 || (f[(cfk_imin(i+1,P.knox-1)-i)*P.si]>=0 ? 1 : 0)!=a0)
    same = 0;

    if((f[(cfk_imax(j-1,0)-j)*P.sj]>=0 ? 1 : 0)!=a0 || (f[(cfk_imin(j+1,P.knoy-1)-j)*P.sj]>=0 ? 1 : 0)!=a0)
    same = 0;

    if((f[cfk_imax(k-1,0)-k]>=0 ? 1 : 0)!=a0 || (f[cfk_imin(k+1,P.knoz-1)-k]>=0 ? 1 : 0)!=a0)
    same = 0;

    if(P.jdir==0 && a0==0)
    same = 0;

    sfr L = 0;
    const device sfr *tx = F + P.aTX + 44*i;
    const device sfr *ty = F + P.aTY + 44*j;
    const device sfr *tz = F + P.aTZ + 44*k;
    sfr h = cfk_min(tx[43],tz[43]);

    if(P.jdir==1)
    h = cfk_min(h,ty[43]);

    if(same==1)
    {
        const sfr sg = (v<0 && cfk_abs(v)>=P.q4) ? -1 : 1;
        const sfr dx = cfk_bdir(P,f,tx,i,P.knox,P.si,sg);
        const sfr dy = P.jdir==1 ? cfk_bdir(P,f,ty,j,P.knoy,P.sj,sg) : 0;
        const sfr dz = cfk_bdir(P,f,tz,k,P.knoz,1,sg);
        const sfr dn = cfk_sqrt(dx*dx + dy*dy + dz*dz);
        const sfr dl = P.jdir==1 ? (tx[42] + ty[42] + tz[42])*P.third : (tx[42] + tz[42])*P.hlf;
        const sfr den = cfk_sqrt(v*v + dn*dn*dl*dl);
        const sfr sn = den>0 ? v/den : 1;

        L = sn - sn*dn;
    }

    F[P.aW + q] = P.ak*F[P.aV + q] + P.bk*v + P.q0*h*L;
}

struct cfk_hjrow
{
    sfr p;
    sfr m;
    sfr n;
    sfr l;
};

CFK_INL cfk_hjrow cfk_kconv(CFK_TP P, const device sfr *f, const device cfk_u8 *A, int st, const device sfr *D, sfr adv,
                            const device sfr *qf, const device sfr *cf, const device sfr *isf, int zdir)
{
    const int a0 = (A[0]/2)%2;
    const int am = (A[-st]/2)%2;
    const int ap = (A[st]/2)%2;
    const int amm = (A[-2*st]/2)%2;
    const int app = (A[2*st]/2)%2;
    const int up = adv>=0 ? 0 : 3;

    sfr q1 = 0;
    sfr q2 = 0;
    sfr q3 = 0;
    sfr q4 = 0;
    sfr q5 = 0;

    if(up==0)
    {
        if(amm==1 && (A[-3*st]/2)%2==1)
        q1 = (f[-2*st]-f[-3*st])/D[-3];
        if(am==1 && amm==1)
        q2 = (f[-st]-f[-2*st])/D[-2];
        if(a0==1 && am==1)
        q3 = (f[0]-f[-st])/D[-1];
        if(ap==1 && (zdir==1 ? app : a0)==1)
        q4 = (f[st]-f[0])/D[0];
        if(app==1 && ap==1)
        q5 = (f[2*st]-f[st])/D[1];
    }

    if(up==3)
    {
        if(am==1 && (zdir==0 ? 1 : amm)==1)
        q1 = (f[-st]-f[-2*st])/D[-2];
        if(a0==1 && am==1)
        q2 = (f[0]-f[-st])/D[-1];
        if(ap==1 && a0==1)
        q3 = (f[st]-f[0])/D[0];
        if(app==1 && ap==1)
        q4 = (f[2*st]-f[st])/D[1];
        if((A[3*st]/2)%2==1 && app==1)
        q5 = (f[3*st]-f[2*st])/D[2];
    }

    const sfr dq12 = q1 - q2;
    const sfr dq23 = q2 - q3;
    const sfr dq32 = q3 - q2;
    const sfr dq34 = q3 - q4;
    const sfr dq43 = q4 - q3;
    const sfr dq54 = q5 - q4;

    const device sfr *s1 = isf + 3*up;
    const device sfr *s2 = isf + 3*(up+1);
    const device sfr *s3 = isf + 3*(up+2);
    const sfr b1 = s1[0]*dq54*dq54 + s1[1]*(dq54)*(dq34) + s1[2]*dq34*dq34 + P.wpsi;
    const sfr b2 = s2[0]*dq23*dq23 + s2[1]*(dq43)*(dq23) + s2[2]*dq43*dq43 + P.wpsi;
    const sfr b3 = s3[0]*dq12*dq12 + s3[1]*(dq32)*(dq12) + s3[2]*dq32*dq32 + P.wpsi;
    const sfr e1 = b1*b1;
    const sfr e2 = b2*b2;
    const sfr e3 = b3*b3;
    const sfr sum = cf[up]/e1 + cf[up+1]/e2 + cf[up+2]/e3;
    const sfr w1 = cf[up]/(P.weps + e1*sum);
    const sfr w2 = cf[up+1]/(P.weps + e2*sum);
    const sfr w3 = cf[up+2]/(P.weps + e3*sum);

    cfk_hjrow r;

    if(up==0)
    {
    r.l = -(f[-3*st]*(-w3*qf[4]/D[-3])
          + f[-2*st]*(w2*qf[3]/D[-2] - w3*(1 - qf[4] - qf[5])/D[-2] + w3*qf[4]/D[-3])
          + f[2*st]*(-w1*qf[1]/D[1]))*adv;

    r.p = (-w1*(1 - qf[0] + qf[1])/D[0] - w2*qf[2]/D[0] + w1*qf[0]/D[-1] + w2*(1 - qf[2] + qf[3])/D[-1] + w3*qf[5]/D[-1])*adv;

    r.m = (-w1*qf[0]/D[-1] - w2*(1 - qf[2] + qf[3])/D[-1] - w3*qf[5]/D[-1] - w2*qf[3]/D[-2] + w3*(1 - qf[4] - qf[5])/D[-2])*adv;

    r.n = (w1*qf[1]/D[1] + w1*(1 - qf[0] + qf[1])/D[0] + w2*qf[2]/D[0])*adv;

    return r;
    }

    r.l = -(f[-2*st]*(w3*qf[11]/D[-2])
          + f[2*st]*(-w1*qf[7]/D[2] + w1*(1 - qf[6] - qf[7])/D[1] - w2*qf[9]/D[1])
          + f[3*st]*(w1*qf[7]/D[2]))*adv;

    r.p = (-w1*qf[6]/D[0] - w2*(1 - qf[8] + qf[9])/D[0] - w3*qf[10]/D[0] + w2*qf[8]/D[-1] + w3*(1 - qf[10] + qf[11])/D[-1])*adv;

    r.m = (-w2*qf[8]/D[-1] - w3*(1 - qf[10] + qf[11])/D[-1] - w3*qf[11]/D[-2])*adv;

    r.n = (-w1*(1 - qf[6] - qf[7])/D[1] + w2*qf[9]/D[1] + w1*qf[6]/D[0] + w2*(1 - qf[8] + qf[9])/D[0] + w3*qf[10]/D[0])*adv;

    return r;
}

CFK_INL sfr cfk_kcross(CFK_TP P, const device sfr *u, int sc, int sd, sfr h, int m)
{
    sfr f1 = P.hlf;
    sfr f2 = P.hlf;

    if(m==1)
    {
    f1 = 1;
    f2 = 0;
    }

    if(m==2)
    {
    f1 = 0;
    f2 = 1;
    }

    return ((f2*u[sd] + f1*u[sd-sc]) - (f2*u[-sd] + f1*u[-sd-sc]))/h;
}

CFK_INL sfr cfk_kstrain(CFK_TP P, const device sfr *F, int i, int j, int k, int q, int b, int c)
{
    const device sfr *u = F + P.aU + q;
    const device sfr *v = F + P.aV + q;
    const device sfr *w = F + P.aW + q;
    const sfr hx = F[P.aP0 + i+P.mg] + F[P.aP0 + i-1+P.mg];
    const sfr hy = F[P.aP1 + j+P.mg] + F[P.aP1 + j-1+P.mg];
    const sfr hz = F[P.aP2 + k+P.mg] + F[P.aP2 + k-1+P.mg];

    const sfr s11 = (u[0] - u[-P.si])/F[P.aN0 + i+P.mg];
    const sfr s22 = (v[0] - v[-P.sj])/F[P.aN1 + j+P.mg];
    const sfr s33 = (w[0] - w[-1])/F[P.aN2 + k+P.mg];
    const sfr s12 = cfk_kcross(P,u,P.si,P.sj,hy,b%4) + cfk_kcross(P,v,P.sj,P.si,hx,(b/4)%4);
    const sfr s13 = cfk_kcross(P,u,P.si,1,hz,(b/16)%4) + cfk_kcross(P,w,1,P.si,hx,(b/64)%4);
    const sfr s23 = cfk_kcross(P,v,P.sj,1,hz,c%4) + cfk_kcross(P,w,1,P.sj,hy,(c/4)%4);

    return P.two*s11*s11 + P.two*s22*s22 + P.two*s33*s33 + s12*s12 + s13*s13 + s23*s23;
}

// Omega^2 = 2 Omegaij Omegaij (strain::Qij2)
CFK_INL sfr cfk_krot(CFK_TP P, const device sfr *F, int i, int j, int k, int q, int b, int c)
{
    const device sfr *u = F + P.aU + q;
    const device sfr *v = F + P.aV + q;
    const device sfr *w = F + P.aW + q;
    const sfr hx = F[P.aP0 + i+P.mg] + F[P.aP0 + i-1+P.mg];
    const sfr hy = F[P.aP1 + j+P.mg] + F[P.aP1 + j-1+P.mg];
    const sfr hz = F[P.aP2 + k+P.mg] + F[P.aP2 + k-1+P.mg];

    const sfr r12 = cfk_kcross(P,u,P.si,P.sj,hy,b%4) - cfk_kcross(P,v,P.sj,P.si,hx,(b/4)%4);
    const sfr r13 = cfk_kcross(P,u,P.si,1,hz,(b/16)%4) - cfk_kcross(P,w,1,P.si,hx,(b/64)%4);
    const sfr r23 = cfk_kcross(P,v,P.sj,1,hz,c%4) - cfk_kcross(P,w,1,P.sj,hy,(c/4)%4);

    return r12*r12 + r13*r13 + r23*r23;
}

CFK_INL void cfk_krow(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);
    const int nf = P.imax*P.si;
    const int m = B[P.bM + q];
    device sfr *R = F + P.aRF + q;

    if(m<128)
    return;

    if((m/64)%2==1)
    {
    R[0] = 1;
    for(int n=1; n<8; ++n)
    R[n*nf] = 0;
    return;
    }

    const device cfk_u8 *A = B + P.bM + nf + q;
    const device sfr *f = F + P.aF + q;
    const device sfr *u = F + P.aU + q;
    const device sfr *v = F + P.aV + q;
    const device sfr *w = F + P.aW + q;

    const cfk_hjrow cx = cfk_kconv(P,f,A,P.si,F + P.aP0 + i+P.mg,P.hlf*(u[0] + u[-P.si]),
                                   F + P.aQX + 12*(i+P.mg),F + P.aCX + 6*(i+P.mg),F + P.aIX + 18*(i+P.mg),0);
    const cfk_hjrow cy = cfk_kconv(P,f,A,P.sj,F + P.aP1 + j+P.mg,P.hlf*(v[0] + v[-P.sj]),
                                   F + P.aQY + 12*(j+P.mg),F + P.aCY + 6*(j+P.mg),F + P.aIY + 18*(j+P.mg),2);
    const cfk_hjrow cz = cfk_kconv(P,f,A,1,F + P.aP2 + k+P.mg,P.hlf*(w[0] + w[-1]),
                                   F + P.aQZ + 12*(k+P.mg),F + P.aCZ + 6*(k+P.mg),F + P.aIZ + 18*(k+P.mg),1);

    const device sfr *nu = F + P.aVI + q;
    const device sfr *ed = F + P.aED + q;
    const sfr n0 = nu[0] + P.q0*ed[0];
    const device sfr *Dx = F + P.aP0 + i+P.mg;
    const device sfr *Dy = F + P.aP1 + j+P.mg;
    const device sfr *Dz = F + P.aP2 + k+P.mg;
    const sfr dx = F[P.aN0 + i+P.mg];
    const sfr dy = F[P.aN1 + j+P.mg];
    const sfr dz = F[P.aN2 + k+P.mg];

    sfr c[6];
    c[0] = P.hlf*(n0 + nu[-P.si] + P.q0*ed[-P.si])/(dx*Dx[-1]);
    c[1] = P.hlf*(nu[P.si] + P.q0*ed[P.si] + n0)/(dx*Dx[0]);
    c[2] = P.hlf*(n0 + nu[-P.sj] + P.q0*ed[-P.sj])/(dy*Dy[-1]);
    c[3] = P.hlf*(nu[P.sj] + P.q0*ed[P.sj] + n0)/(dy*Dy[0]);
    c[4] = P.hlf*(n0 + nu[-1] + P.q0*ed[-1])/(dz*Dz[-1]);
    c[5] = P.hlf*(nu[1] + P.q0*ed[1] + n0)/(dz*Dz[0]);

    sfr p = cx.p + cy.p + cz.p;

    for(int n=0; n<6; ++n)
    {
    p = p + c[n];
    c[n] = -c[n];
    }

    c[0] = c[0] + cx.m;
    c[1] = c[1] + cx.n;
    c[2] = c[2] + cy.m;
    c[3] = c[3] + cy.n;
    c[4] = c[4] + cz.m;
    c[5] = c[5] + cz.n;

    sfr r = cx.l + cy.l + cz.l + f[0]*P.rdt;
    p = p + P.rdt;

    if(P.first==1 || A[0]%2==0)
    {
    p = p + P.q1*cfk_max(F[P.aRK + q],0);

    int bb = 0;
    int bc = 0;

    if(P.first==1 && ed[0]<=0)
    {
    bb = A[nf];
    bc = A[2*nf];
    }

    sfr s = P.q2*cfk_kstrain(P,F,i,j,k,q,bb,bc);

    if(P.first==0)
    s = s*F[P.aPG + q];

    r = r + s;
    }

    // T 45, k: the buoyancy term (strain::pk_b), a sink implicit, a source on the right-hand side (not with T 45 2);
    // aPGR the density, q4, gacc, q3 the gravity of the directions over 0.85, bk the lower limit of k
    if(P.pgr>0)
    {
    const device sfr *ro = F + P.aPGR + q;
    const sfr gb = -(F[P.aPG + q]/ro[0])*(P.q4*(ro[P.si] - ro[-P.si])/(Dx[0] + Dx[-1])
                                        + P.gacc*(ro[P.sj] - ro[-P.sj])/(Dy[0] + Dy[-1])
                                        + P.q3*(ro[1] - ro[-1])/(Dz[0] + Dz[-1]));

    if(gb<0)
    p = p - gb/cfk_max(f[0],P.bk);

    if(gb>0 && P.pgr==1)
    r = r + gb;
    }

    if((A[0]/4)%2==1)
    {
    r = r - c[0]*f[-P.si];
    c[0] = 0;
    }

    for(int n=0; n<6; ++n)
    if((m>>n)%2==1)
    {
    p = p + c[n];
    c[n] = 0;
    }

    R[0] = p;
    for(int n=0; n<6; ++n)
    R[(n+1)*nf] = c[n];
    R[7*nf] = r;
}

CFK_INL void cfk_kwall(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int o = P.bM + 4*g;
    const int q = B[o] + 256*(B[o+1] + 256*(B[o+2] + 256*B[o+3]));
    const int nf = P.imax*P.si;
    const device sfr *t = F + P.aX0 + 3*g;
    device sfr *R = F + P.aRF + q;
    const sfr kk = F[P.aF + q];

    if(P.first==1)
    {
    R[0] = 1;
    for(int n=1; n<7; ++n)
    R[n*nf] = 0;
    R[7*nf] = cfk_sqrt(cfk_max(kk,0))*t[2];
    return;
    }

    const sfr a = P.hlf*(F[P.aU + q] + F[P.aU + q-P.si]);
    const sfr b = P.hlf*(F[P.aV + q] + F[P.aV + q-P.sj]);
    const sfr c = P.hlf*(F[P.aW + q] + F[P.aW + q-1]);
    const sfr s = cfk_sqrt(a*a + b*b + c*c);

    R[0] = R[0] + cfk_sqrt(cfk_abs(kk))*t[0];
    R[7*nf] = R[7*nf] + ((s*s)*s)*t[1];
}

CFK_INL void cfk_kjac(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(B[P.bM + q]<128)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    const int nf = P.imax*P.si;
    const device sfr *R = F + P.aRF + q;
    const device sfr *x = F + P.aXI + q;

    const sfr s = R[nf]*x[-P.si] + R[2*nf]*x[P.si] + R[3*nf]*x[-P.sj] + R[4*nf]*x[P.sj] + R[5*nf]*x[-1] + R[6*nf]*x[1];
    const sfr y = (R[7*nf] - s)/R[0];
    const sfr d = y - x[0];
    const sfr e = cfk_abs(y) + P.q0;
    const sfr z = d/e;

    F[P.aYO + q] = y;
    F[P.aOUT + q] = z*z;
}

CFK_INL void cfk_kdamp(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(B[P.bM + q]<128)
    return;

    // T 45: k not below 0
    if(P.first==9)
    {
    F[P.aF + q] = cfk_max(F[P.aF + q],0);
    return;
    }

    const sfr dz = F[P.aN2 + k+P.mg];
    const sfr e = P.q0*(F[P.aN0 + i+P.mg] + F[P.aN1 + j+P.mg] + dz);
    const sfr ph = F[P.aPHI + q];
    const sfr ab = cfk_abs(ph);

    if(ab>=e)
    return;

    const sfr w = P.hlf*(1 + cfk_cos((P.pi*ph)/e));

    if(w<=0)
    return;

    sfr ly = P.q1;

    if(P.first==2)
    {
    const sfr wd = F[P.aRK + q];
    ly = 1/(1/P.q1 + 1/(wd>P.tiny ? wd : 1/P.tiny));
    }

    if(P.first==3)
    {
    const sfr h = F[P.aPG + (i-P.imin)*P.jmax + j-P.jmin];
    ly = h>0 ? P.q1*h : -1;
    }

    if(ly<=0)
    return;

    ly = cfk_max(ly,P.hlf*dz);

    F[P.aXI + q] = cfk_max(F[P.aXI + q],w*((P.q2*cfk_sqrt(cfk_abs(F[P.aF + q])))/ly));
}

CFK_INL void cfk_kedv(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(B[P.bM + q]<128)
    return;

    const int nf = P.imax*P.si;
    const sfr kk = F[P.aF + q];
    const sfr om = F[P.aRK + q];

    sfr e = cfk_max(kk/(om>P.tiny ? om : 1/P.tiny),0);

    if(P.first==1)
    {
    const sfr s = cfk_sqrt(cfk_kstrain(P,F,i,j,k,q,B[P.bM + 2*nf + q],B[P.bM + 3*nf + q]));
    e = cfk_min(e,cfk_abs(P.q0*kk)/(s + P.tiny));
    }

    e = cfk_max(e,P.q1*F[P.aVI + q]);

    F[P.aED + q] = e;

    // T 41 1: the bound for waves (strain::stab_ratio), q2 = cmu alpha/(lambda2 beta)
    if(P.q2>0)
    {
    const int bb = B[P.bM + 2*nf + q];
    const int bc = B[P.bM + 3*nf + q];
    const sfr s2 = cfk_kstrain(P,F,i,j,k,q,bb,bc);

    if(s2>P.tiny)
    e = cfk_max(cfk_min(e,cfk_max(kk/(om>P.tiny ? om : 1/P.tiny),0)*(P.q2*cfk_krot(P,F,i,j,k,q,bb,bc)/s2)),P.q1*F[P.aVI + q]);
    }

    F[P.aYO + q] = e*F[P.aPG + (i-P.imin)*P.jmax + j-P.jmin];
}

CFK_INL void cfk_kcopy(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int o = P.bM + 8*g;
    const int q = B[o] + 256*(B[o+1] + 256*(B[o+2] + 256*B[o+3]));
    const int s = B[o+4] + 256*(B[o+5] + 256*(B[o+6] + 256*B[o+7]));

    F[P.aU + q] = F[P.aU + s];
}

CFK_INL void cfk_acopy(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    F[P.aYO + g] = F[P.aXI + g];
}

CFK_INL void cfk_rsum(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int j = g%P.knoy;
    const int i = g/P.knoy;
    const int q = cfk_q(P,i,j,0);

    sfr s = 0;

    for(int k=0; k<P.knoz; ++k)
    s = s + F[P.aOUT + q + k];

    F[P.aF + g] = s;
}

CFK_INL int cfk_swet(CFK_TP P, const device sfr *F, const device cfk_u8 *B, int q)
{
    return (B[P.bM + 3*(P.imax*P.si) + q]==1 && F[P.aPHI + q]>=P.q0) ? 1 : 0;
}

CFK_INL void cfk_smark(CFK_TP P, int g, device sfr *F, device cfk_u8 *B)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int q = cfk_q(P,i,j,k);
    const int nf = P.imax*P.si;
    const int w = cfk_swet(P,F,B,q);

    B[P.bM + q] = (w==1 || cfk_swet(P,F,B,q+P.si)==1) ? 1 : 0;
    B[P.bM + 2*nf + q] = (w==1 || cfk_swet(P,F,B,q+1)==1) ? 1 : 0;

    if(P.jdir==1)
    B[P.bM + nf + q] = (w==1 || cfk_swet(P,F,B,q+P.sj)==1) ? 1 : 0;

    B[P.bM + 4*nf + q] = (B[P.bM + 3*nf + q]==1) ? (w==1 ? 1 : 9) : 0;
}

CFK_INL void cfk_slayer(CFK_TP P, int g, device sfr *F, device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);
    const int nf = P.imax*P.si;
    const int L = P.first;

    int st[6];
    st[0] = -P.si;
    st[1] = P.si;
    st[2] = -1;
    st[3] = 1;
    st[4] = -P.sj;
    st[5] = P.sj;
    const int nn = (P.jdir==1) ? 6 : 4;

    for(int c=0; c<3; ++c)
    {
        device cfk_u8 *m = B + P.bM + c*nf + q;

        if(m[0]!=0 || (c==1 && P.jdir==0))
        continue;

        device sfr *u = F + ((c==0) ? P.aU : ((c==1) ? P.aV : P.aW)) + q;
        sfr s = 0;
        int n = 0;

        for(int d=0; d<nn; ++d)
        {
            const int b = m[st[d]];

            if(b>=1 && b<=L+1)
            {
            s = s + u[st[d]];
            n = n + 1;
            }
        }

        if(n>0)
        {
        u[0] = s/sfr(n);
        m[0] = cfk_u8(L+2);
        }

        if(n==0 && L==2)
        u[0] = 0;
    }

    device cfk_u8 *l = B + P.bM + 4*nf + q;

    if(L<P.n56 && l[0]==9)
    {
        int n = 0;

        for(int d=0; d<nn; ++d)
        if(l[st[d]]==L+1)
        n = n + 1;

        if(n>0)
        l[0] = cfk_u8(L+2);
    }
}

CFK_INL void cfk_scol(CFK_TP P, int g, device sfr *F, device cfk_u8 *B)
{
    const int j = g%P.knoy;
    const int i = g/P.knoy;
    const int q0 = cfk_q(P,i,j,0);
    device cfk_u8 *l = B + P.bM + 4*(P.imax*P.si) + q0;

    int lo = P.knoz;
    int hi = -1;

    for(int k=0; k<P.knoz; ++k)
    {
        const int b = l[k];

        if(b<2 || b==9)
        continue;

        lo = (hi<0) ? k : lo;
        hi = k;

        if(l[k-P.si]==9 || l[k+P.si]==9 || l[k-1]==9 || l[k+1]==9 || (P.jdir==1 && (l[k-P.sj]==9 || l[k+P.sj]==9)))
        l[k] = cfk_u8(b+10);
    }

    F[P.aX0 + g] = sfr(lo);
    F[P.aXI + g] = sfr(hi);
}

CFK_INL void cfk_scon(CFK_TP P, int g, device sfr *F, device cfk_u8 *B)
{
    F[P.aOUT + g] = 0;

    if(F[P.aF]>0)
    return;

    const int j = g%P.knoy;
    const int i = g/P.knoy;
    const int lo = int(F[P.aX0 + g]);
    const int hi = int(F[P.aXI + g]);
    device cfk_u8 *l = B + P.bM + 4*(P.imax*P.si) + cfk_q(P,i,j,0);
    int n = 0;

    for(int m=0; m<2*(hi-lo+1); ++m)
    {
        const int k = (m<=hi-lo) ? lo+m : hi-(m-(hi-lo+1));
        const int b = l[k];

        if(b!=2 && b!=3)
        continue;

        if(l[k-P.si]>=12 || l[k+P.si]>=12 || l[k-1]>=12 || l[k+1]>=12 || (P.jdir==1 && (l[k-P.sj]>=12 || l[k+P.sj]>=12)))
        {
        l[k] = cfk_u8(b+10);
        n = n + 1;
        }
    }

    F[P.aOUT + g] = sfr(n);
}

CFK_INL void cfk_sumax(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    F[P.aOUT + g] = 0;

    if(F[P.aF]<=0 || F[P.aF + 5]>0 || F[P.aF + 3]>0)
    return;

    const int j = g%P.knoy;
    const int i = g/P.knoy;
    const int lo = int(F[P.aX0 + g]);
    const int hi = int(F[P.aXI + g]);
    const int q0 = cfk_q(P,i,j,0);
    const device cfk_u8 *l = B + P.bM + 4*(P.imax*P.si) + q0;
    sfr s = 0;

    for(int k=lo; k<=hi; ++k)
    {
        if(l[k]<12)
        continue;

        F[P.aYO + q0+k] = 0;
        s = cfk_max(s,cfk_max(cfk_abs(F[P.aU + q0+k]),cfk_abs(F[P.aW + q0+k])));

        if(P.jdir==1)
        s = cfk_max(s,cfk_abs(F[P.aV + q0+k]));
    }

    F[P.aOUT + g] = s;
}

CFK_INL void cfk_ssor(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    if(P.first==0)
    F[P.aOUT + g] = 0;

    if(F[P.aF]<=0 || F[P.aF + 5]>0 || F[P.aF + 3]>=P.q2)
    return;

    const int j = g%P.knoy;
    const int i = g/P.knoy;
    const int lo = int(F[P.aX0 + g]);
    const int hi = int(F[P.aXI + g]);
    const int q0 = cfk_q(P,i,j,0);
    const device cfk_u8 *l = B + P.bM + 4*(P.imax*P.si) + q0;
    device sfr *y = F + P.aYO + q0;
    const device sfr *u = F + P.aU + q0;
    const device sfr *v = F + P.aV + q0;
    const device sfr *w = F + P.aW + q0;

    const sfr dx = F[P.aN0 + i+P.mg];
    const sfr dy = F[P.aN1 + j+P.mg];
    const sfr xe = 1/(F[P.aP0 + i+P.mg]*dx);
    const sfr xw = 1/(F[P.aP0 + i-1+P.mg]*dx);
    const sfr yn = 1/(F[P.aP1 + j+P.mg]*dy);
    const sfr ys = 1/(F[P.aP1 + j-1+P.mg]*dy);
    sfr rs = F[P.aOUT + g];

    for(int k=lo+(i+j+lo+P.first+P.i0)%2; k<=hi; k=k+2)
    {
        if(l[k]<12)
        continue;

        const sfr dz = F[P.aN2 + k+P.mg];
        const sfr zt = 1/(F[P.aP2 + k+P.mg]*dz);
        const sfr zb = 1/(F[P.aP2 + k-1+P.mg]*dz);
        const sfr y0 = y[k];
        sfr dg = 0;
        sfr of = 0;

        int b = l[k+P.si];
        if(b>=9)
        {
        dg = dg + xe;
        of = of + xe*(((b>=12) ? y[k+P.si] : 0) - y0);
        }

        b = l[k-P.si];
        if(b>=9)
        {
        dg = dg + xw;
        of = of + xw*(((b>=12) ? y[k-P.si] : 0) - y0);
        }

        b = l[k+1];
        if(b>=9)
        {
        dg = dg + zt;
        of = of + zt*(((b>=12) ? y[k+1] : 0) - y0);
        }

        b = l[k-1];
        if(b>=9)
        {
        dg = dg + zb;
        of = of + zb*(((b>=12) ? y[k-1] : 0) - y0);
        }

        sfr d = (u[k]-u[k-P.si])/dx + (w[k]-w[k-1])/dz;

        if(P.jdir==1)
        {
        b = l[k+P.sj];
        if(b>=9)
        {
        dg = dg + yn;
        of = of + yn*(((b>=12) ? y[k+P.sj] : 0) - y0);
        }

        b = l[k-P.sj];
        if(b>=9)
        {
        dg = dg + ys;
        of = of + ys*(((b>=12) ? y[k-P.sj] : 0) - y0);
        }

        d = d + (v[k]-v[k-P.sj])/dy;
        }

        if(dg<=0)
        continue;

        const sfr r = of - d;
        rs = cfk_max(rs,cfk_abs(r)*dx);
        y[k] = y0 + P.q3*r/dg;
    }

    F[P.aOUT + g] = rs;
}

CFK_INL int cfk_sopen(int a, int b)
{
    return (a>=9 && b>=9 && (a>=12 || b>=12)) ? 1 : 0;
}

CFK_INL void cfk_sgrad(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    if(P.first==0)
    F[P.aOUT + g] = 0;

    if(F[P.aF + 5]<=0 || (P.first==1 && F[P.aF + 6]<=0))
    return;

    const int j = g%P.knoy;
    const int i = g/P.knoy;
    int lo = int(F[P.aX0 + g]);
    int hi = int(F[P.aXI + g]);

    if(i+1<P.knox)
    {
    lo = cfk_imin(lo,int(F[P.aX0 + g+P.knoy]));
    hi = -cfk_imin(-hi,-int(F[P.aXI + g+P.knoy]));
    }

    if(P.jdir==1 && j+1<P.knoy)
    {
    lo = cfk_imin(lo,int(F[P.aX0 + g+1]));
    hi = -cfk_imin(-hi,-int(F[P.aXI + g+1]));
    }

    lo = (lo>0) ? lo-1 : 0;

    const int q0 = cfk_q(P,i,j,0);
    const device cfk_u8 *l = B + P.bM + 4*(P.imax*P.si) + q0;
    const device sfr *y = F + P.aYO + q0;
    sfr s = 0;

    for(int k=lo; k<=hi; ++k)
    {
        const int b = l[k];

        if(b<9)
        continue;

        const sfr y0 = (b>=12) ? y[k] : 0;
        const int bx = l[k+P.si];
        const int bz = l[k+1];
        const int by = (P.jdir==1) ? l[k+P.sj] : 0;

        if(cfk_sopen(b,bx)==1)
        {
        const sfr d = (((bx>=12) ? y[k+P.si] : 0) - y0)/F[P.aP0 + i+P.mg];
        s = cfk_max(s,cfk_abs(d));
        if(P.first==1)
        F[P.aU + q0+k] = F[P.aU + q0+k] - d;
        }

        if(cfk_sopen(b,bz)==1)
        {
        const sfr d = (((bz>=12) ? y[k+1] : 0) - y0)/F[P.aP2 + k+P.mg];
        s = cfk_max(s,cfk_abs(d));
        if(P.first==1)
        F[P.aW + q0+k] = F[P.aW + q0+k] - d;
        }

        if(cfk_sopen(b,by)==1)
        {
        const sfr d = (((by>=12) ? y[k+P.sj] : 0) - y0)/F[P.aP1 + j+P.mg];
        s = cfk_max(s,cfk_abs(d));
        if(P.first==1)
        F[P.aV + q0+k] = F[P.aV + q0+k] - d;
        }
    }

    if(P.first==0)
    F[P.aOUT + g] = s;
}

CFK_INL void cfk_srow(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    sfr s = 0;

    for(int j=0; j<P.knoy; ++j)
    s = cfk_max(s,F[P.aOUT + g*P.knoy + j]);

    F[P.aED + g] = s;
}

CFK_INL void cfk_sstate(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    device sfr *S = F + P.aF;

    if(P.first==0)
    {
    for(int n=0; n<8; ++n)
    S[n] = 0;
    return;
    }

    sfr m = 0;

    for(int i=0; i<P.knox; ++i)
    m = cfk_max(m,F[P.aED + i]);

    if(P.first==1 && S[0]<=0)
    {
    S[0] = (m>0) ? 0 : 1;
    S[7] = S[7] + 1;
    }

    if(P.first==2 && S[0]>0 && S[5]<=0 && S[3]<=0)
    {
    S[1] = m;
    S[2] = P.q0*m + P.q1;
    }

    if(P.first==3 && S[0]>0 && S[5]<=0 && S[3]<P.q2)
    {
    S[3] = S[3] + 1;
    S[4] = m;
    S[5] = (m<S[2]) ? 1 : 0;
    }

    if(P.first==4 && S[5]>0)
    S[6] = (m>S[1]) ? 0 : 1;
}

struct cfk_v3
{
    sfr x;
    sfr y;
    sfr z;
};

struct cfk_v4
{
    sfr v;
    sfr x;
    sfr y;
    sfr z;
};

struct cfk_br
{
    int i;
    sfr s;
};

struct cfk_at
{
    cfk_br x;
    cfk_br y;
    cfk_br z;
};

CFK_INL int cfk_pfirst(CFK_TP P, const device sfr *F, int c, int k)
{
    return int(F[P.aRF + 2*c])*4096 + int(F[P.aRF + 2*c+1]) + int(F[P.aRX + c*(P.knoz+1) + k]);
}

CFK_INL int cfk_pstart(CFK_TP P, const device sfr *F, int c)
{
    return int(F[P.aRF + 2*c])*4096 + int(F[P.aRF + 2*c+1]);
}

CFK_INL int cfk_pbelow(CFK_TP P, const device sfr *F, int c, int k)
{
    return int(F[P.aRX + c*(P.knoz+1) + ((k<0) ? 0 : ((k>P.knoz) ? P.knoz : k))]);
}

CFK_INL cfk_br cfk_pcen(CFK_TP P, const device sfr *F, int aN, int aP, int i, sfr q)
{
    cfk_br b;

    if(q>=P.hlf)
    {
    b.i = i;
    b.s = (q-P.hlf)*F[aN + i+P.mg]/F[aP + i+P.mg];
    }
    else
    {
    b.i = i-1;
    b.s = 1 - (P.hlf-q)*F[aN + i+P.mg]/F[aP + i-1+P.mg];
    }

    return b;
}

CFK_INL cfk_br cfk_pstep(CFK_TP P, const device sfr *F, int aN, int n, int i, sfr q, sfr d)
{
    cfk_br b;
    b.i = i;
    b.s = q + d/F[aN + i+P.mg];

    for(int m=0; m<4; ++m)
    {
        if(b.s>=1 && b.i<n+1)
        {
        b.s = (b.s-1)*F[aN + b.i+P.mg]/F[aN + b.i+1+P.mg];
        b.i = b.i+1;
        }
        else
        if(b.s<0 && b.i>-2)
        {
        b.s = 1 + b.s*F[aN + b.i+P.mg]/F[aN + b.i-1+P.mg];
        b.i = b.i-1;
        }
    }

    return b;
}

CFK_INL cfk_at cfk_pwalk(CFK_TP P, const device sfr *F, cfk_at a, sfr dx, sfr dy, sfr dz)
{
    cfk_at b;
    b.x = cfk_pstep(P,F,P.aN0,P.knox,a.x.i,a.x.s,dx);
    b.y = cfk_pstep(P,F,P.aN1,P.knoy,a.y.i,a.y.s,dy);
    b.z = cfk_pstep(P,F,P.aN2,P.knoz,a.z.i,a.z.s,dz);
    return b;
}

CFK_INL cfk_v4 cfk_pval(CFK_TP P, const device sfr *F, int aA, int c, cfk_at a)
{
    const cfk_br cx = cfk_pcen(P,F,P.aN0,P.aP0,a.x.i,a.x.s);
    const cfk_br cy = cfk_pcen(P,F,P.aN1,P.aP1,a.y.i,a.y.s);
    const cfk_br cz = cfk_pcen(P,F,P.aN2,P.aP2,a.z.i,a.z.s);
    const int i0 = (c==0) ? a.x.i-1 : cx.i;
    const int j0 = (c==1) ? a.y.i-1 : cy.i;
    const int k0 = (c==2) ? a.z.i-1 : cz.i;
    const sfr tx = (c==0) ? a.x.s : cx.s;
    const sfr ty = (c==1) ? a.y.s : cy.s;
    const sfr tz = (c==2) ? a.z.s : cz.s;
    const sfr hx = (c==0) ? F[P.aN0 + a.x.i+P.mg] : F[P.aP0 + i0+P.mg];
    const sfr hy = (c==1) ? F[P.aN1 + a.y.i+P.mg] : F[P.aP1 + j0+P.mg];
    const sfr hz = (c==2) ? F[P.aN2 + a.z.i+P.mg] : F[P.aP2 + k0+P.mg];
    const int g = aA + cfk_q(P,i0,j0,k0);

    const sfr a000 = F[g];
    const sfr a001 = F[g+1];
    const sfr a010 = F[g+P.sj];
    const sfr a011 = F[g+P.sj+1];
    const sfr a100 = F[g+P.si];
    const sfr a101 = F[g+P.si+1];
    const sfr a110 = F[g+P.si+P.sj];
    const sfr a111 = F[g+P.si+P.sj+1];

    const sfr b00 = a000 + tz*(a001-a000);
    const sfr b01 = a010 + tz*(a011-a010);
    const sfr b10 = a100 + tz*(a101-a100);
    const sfr b11 = a110 + tz*(a111-a110);
    const sfr c0 = b00 + ty*(b01-b00);
    const sfr c1 = b10 + ty*(b11-b10);
    const sfr d0 = (a001-a000) + ty*((a011-a010)-(a001-a000));
    const sfr d1 = (a101-a100) + ty*((a111-a110)-(a101-a100));

    cfk_v4 r;
    r.v = c0 + tx*(c1-c0);
    r.x = (c1-c0)/hx;
    r.y = ((b01-b00) + tx*((b11-b10)-(b01-b00)))/hy;
    r.z = (d0 + tx*(d1-d0))/hz;
    return r;
}

CFK_INL cfk_v3 cfk_pvec(CFK_TP P, const device sfr *F, int aA, int aB, int aC, cfk_at a)
{
    cfk_v3 r;
    r.x = cfk_pval(P,F,aA,0,a).v;
    r.y = cfk_pval(P,F,aB,1,a).v;
    r.z = cfk_pval(P,F,aC,2,a).v;
    return r;
}

CFK_INL cfk_at cfk_pplace(CFK_TP P, const device sfr *F, int n)
{
    const int c = int(F[P.aED + 6*n]);
    cfk_at a;
    a.x.i = c/P.knoy;
    a.y.i = c%P.knoy;
    a.z.i = int(F[P.aED + 6*n+1]);
    a.x.s = F[P.aX0 + 4*n];
    a.y.s = F[P.aX0 + 4*n+1];
    a.z.s = F[P.aX0 + 4*n+2];
    return a;
}

CFK_INL int cfk_pvat(CFK_TP P, const device sfr *F, int n)
{
    return P.aXI + 12*(int(F[P.aED + 6*n+4])*4096 + int(F[P.aED + 6*n+5]));
}

CFK_INL int cfk_pfree(CFK_TP P, const device cfk_u8 *B, cfk_at a)
{
    if(a.x.i<0 || a.x.i>=P.knox || a.y.i<0 || a.y.i>=P.knoy || a.z.i<0 || a.z.i>=P.knoz)
    return 0;

    if(a.x.s<0 || a.x.s>=1 || a.y.s<0 || a.y.s>=1 || a.z.s<0 || a.z.s>=1)
    return 0;

    return (B[P.bFLAG + (a.x.i*P.knoy + a.y.i)*P.knoz + a.z.i]==0) ? 1 : 0;
}

CFK_INL void cfk_pmove(CFK_TP P, int n, device sfr *F, const device cfk_u8 *B)
{
    const cfk_at a = cfk_pplace(P,F,n);
    device sfr *d = F + P.aYO + 4*n;
    device sfr *v = F + P.aDX + 12*n;
    const int old = cfk_pvat(P,F,n);

    d[3] = 1;
    F[P.aED + 6*n+4] = n/4096;
    F[P.aED + 6*n+5] = n%4096;

    if(cfk_pfree(P,B,a)==0 || cfk_pval(P,F,P.aPHI,3,a).v<P.q0)
    {
        for(int m=0; m<12; ++m)
        v[m] = F[old + m];

        return;
    }

    const cfk_v4 u = cfk_pval(P,F,P.aU,0,a);
    const cfk_v4 q = cfk_pval(P,F,P.aV,1,a);
    const cfk_v4 w = cfk_pval(P,F,P.aW,2,a);

    v[0] = u.v;
    v[1] = q.v;
    v[2] = w.v;
    v[3] = u.x;
    v[4] = u.y;
    v[5] = u.z;
    v[6] = q.x;
    v[7] = q.y;
    v[8] = q.z;
    v[9] = w.x;
    v[10] = w.y;
    v[11] = w.z;

    const sfr h2 = P.q1*P.hlf;
    const sfr h3 = P.q1*(P.hlf+P.quarter);
    const cfk_v3 u2 = cfk_pvec(P,F,P.aU,P.aV,P.aW,cfk_pwalk(P,F,a,h2*u.v,h2*q.v,h2*w.v));
    const cfk_v3 u3 = cfk_pvec(P,F,P.aU,P.aV,P.aW,cfk_pwalk(P,F,a,h3*u2.x,h3*u2.y,h3*u2.z));

    d[0] = P.q1*(2*u.v + 3*u2.x + 4*u3.x)/9;
    d[1] = P.q1*(2*q.v + 3*u2.y + 4*u3.y)/9;
    d[2] = P.q1*(2*w.v + 3*u2.z + 4*u3.z)/9;
    d[3] = (cfk_pfree(P,B,cfk_pwalk(P,F,a,d[0],d[1],d[2]))==1) ? 0 : 1;
}

CFK_INL void cfk_pshift(CFK_TP P, int n, device sfr *F, const device cfk_u8 *B)
{
    const cfk_at a = cfk_pplace(P,F,n);
    device sfr *d = F + P.aYO + 4*n;
    device sfr *v = F + P.aXI + 12*n;

    d[0] = 0;
    d[1] = 0;
    d[2] = 0;
    d[3] = 1;

    if(cfk_pfree(P,B,a)==0)
    return;

    const cfk_v3 s = cfk_pvec(P,F,P.aUC,P.aVC,P.aWC,a);
    const sfr l = cfk_sqrt(s.x*s.x + s.y*s.y + s.z*s.z);

    v[0] = 0;
    v[1] = 0;
    v[2] = 0;

    if(l<=0)
    {
    d[3] = 0;
    return;
    }

    const sfr f = cfk_min(P.onep,P.q0/l);
    const cfk_at b = cfk_pwalk(P,F,a,f*s.x,f*s.y,f*s.z);

    if(cfk_pfree(P,B,b)==0)
    return;

    const cfk_v3 u0 = cfk_pvec(P,F,P.aU,P.aV,P.aW,a);
    const cfk_v3 u1 = cfk_pvec(P,F,P.aU,P.aV,P.aW,b);

    d[0] = f*s.x;
    d[1] = f*s.y;
    d[2] = f*s.z;
    d[3] = 0;
    v[0] = u1.x-u0.x;
    v[1] = u1.y-u0.y;
    v[2] = u1.z-u0.z;
}

CFK_INL sfr cfk_phat(CFK_TP P, int a, sfr q, sfr lo, sfr hi)
{
    if(a==0)
    return (q>=P.hlf) ? 1 - (q-P.hlf)*hi : 1 - (P.hlf-q)*lo;

    if(a<0)
    return (q>P.hlf) ? (q-P.hlf)*hi : 0;

    return (q<P.hlf) ? (P.hlf-q)*lo : 0;
}

CFK_INL cfk_v4 cfk_pside(CFK_TP P, const device sfr *F, int aN, int aP, int a, int i, int face)
{
    const sfr h = F[aN + i+P.mg];
    const sfr l = F[aP + i-1+P.mg];
    const sfr u = F[aP + i+P.mg];
    cfk_v4 r;
    r.v = h;
    r.x = h/l;
    r.y = h/u;
    r.z = (face==1) ? ((a==0) ? h : 0) : P.hlf*h + ((a<0) ? u : ((a>0) ? -l : 0));
    return r;
}

CFK_INL void cfk_pface(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int c = P.ipol;
    const int nf = P.imax*P.si;
    const int o = P.aOUT + cfk_q(P,i,j,k);

    sfr sw = 0;
    sfr sv = 0;
    sfr lo = P.q1;
    sfr hi = -P.q1;

    for(int a=((c==0) ? 0 : -1); a<=1; ++a)
    for(int b=((c==1) ? 0 : -1); b<=1; ++b)
    {
        const int ii = i+a;
        const int jj = j+b;

        if(ii<0 || ii>=P.knox || jj<0 || jj>=P.knoy)
        continue;

        const int col = ii*P.knoy+jj;

        if(cfk_pbelow(P,F,col,k+2)<=cfk_pbelow(P,F,col,(c==2) ? k : k-1))
        continue;

        const int start = cfk_pstart(P,F,col);
        const cfk_v4 sx = cfk_pside(P,F,P.aN0,P.aP0,a,ii,(c==0) ? 1 : 0);
        const cfk_v4 sy = cfk_pside(P,F,P.aN1,P.aP1,b,jj,(c==1) ? 1 : 0);

    for(int e=((c==2) ? 0 : -1); e<=1; ++e)
    {
        const int kk = k+e;

        if(kk<0 || kk>=P.knoz)
        continue;

        const int n0 = start + cfk_pbelow(P,F,col,kk);
        const int n1 = start + cfk_pbelow(P,F,col,kk+1);

        if(n1<=n0)
        continue;

        const cfk_v4 sz = cfk_pside(P,F,P.aN2,P.aP2,e,kk,(c==2) ? 1 : 0);

        for(int n=n0; n<n1; ++n)
        {
            const device sfr *x = F + P.aX0 + 4*n;
            const sfr x0 = x[0];
            const sfr x1 = x[1];
            const sfr x2 = x[2];
            const sfr wx = (c==0) ? ((a==0) ? x0 : 1-x0) : cfk_phat(P,a,x0,sx.x,sx.y);
            const sfr wy = (c==1) ? ((b==0) ? x1 : 1-x1) : cfk_phat(P,b,x1,sy.x,sy.y);
            const sfr wz = (c==2) ? ((e==0) ? x2 : 1-x2) : cfk_phat(P,e,x2,sz.x,sz.y);
            const sfr w = wx*wy*wz;

            if(w<=0)
            continue;

            const device sfr *v = F + cfk_pvat(P,F,n);
            const sfr m = x[3]*w;
            const sfr u = v[c];

            sw = sw + m;
            sv = sv + m*(u + v[3+3*c]*(sx.z-x0*sx.v) + v[4+3*c]*(sy.z-x1*sy.v) + v[5+3*c]*(sz.z-x2*sz.v));
            lo = cfk_min(lo,u);
            hi = cfk_max(hi,u);
        }
    }
    }

    F[o] = sw;
    F[o + nf] = sv;
    F[o + 2*nf] = lo;
    F[o + 3*nf] = hi;
}

CFK_INL int cfk_pmir(int i, int n)
{
    return (i<0) ? -1-i : ((i>=n) ? 2*n-1-i : i);
}

CFK_INL sfr cfk_plow(CFK_TP P, const device sfr *F, int aN, int n, int i, int a, sfr x)
{
    sfr o = -x*F[aN + i+P.mg];

    for(int m=0; m<a; ++m)
    o = o + F[aN + cfk_pmir(i+m,n)+P.mg];

    for(int m=-1; m>=a; --m)
    o = o - F[aN + cfk_pmir(i+m,n)+P.mg];

    return o;
}

CFK_INL sfr cfk_pgap(sfr o, sfr w)
{
    return (o>0) ? o : ((o+w<0) ? -(o+w) : 0);
}

CFK_INL void cfk_pfrac(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int c = int(F[P.aXP + 2*g]);
    const int k = int(F[P.aXP + 2*g+1]);
    const int j = c%P.knoy;
    const int i = c/P.knoy;
    const int r = P.n56;
    const sfr R2 = F[P.aVI + c*P.knoz+k];
    const int inner = (k>=r && k+r<P.knoz) ? 1 : 0;
    sfr s = 0;

    for(int a=-r; a<=r; ++a)
    {
        const int ii = cfk_pmir(i+a,P.knox);

        if((i+a<0 && P.i0==1) || (i+a>=P.knox && P.j0==1))
        continue;

        const sfr ox = cfk_plow(P,F,P.aN0,P.knox,i,a,P.hlf);
        const sfr wx = F[P.aN0 + ii+P.mg];
        const sfr gx = cfk_pgap(ox,wx);

        for(int b=-r; b<=r; ++b)
        {
            const int jj = cfk_pmir(j+b,P.knoy);
            const sfr oy = cfk_plow(P,F,P.aN1,P.knoy,j,b,P.hlf);
            const sfr wy = F[P.aN1 + jj+P.mg];
            const sfr gy = cfk_pgap(oy,wy);
            const sfr gh = gx*gx + gy*gy;
            const int col = ii*P.knoy+jj;

            if(gh>=R2 || (inner==1 && cfk_pbelow(P,F,col,k+r+1)<=cfk_pbelow(P,F,col,k-r)))
            continue;

            const int start = cfk_pstart(P,F,col);

            for(int e=-r; e<=r; ++e)
            {
                const int kk = cfk_pmir(k+e,P.knoz);
                const sfr oz = cfk_plow(P,F,P.aN2,P.knoz,k,e,P.hlf);
                const sfr wz = F[P.aN2 + kk+P.mg];
                const sfr gz = cfk_pgap(oz,wz);

                if(gh + gz*gz>=R2)
                continue;

                const int n0 = start + cfk_pbelow(P,F,col,kk);
                const int n1 = start + cfk_pbelow(P,F,col,kk+1);

                for(int n=n0; n<n1; ++n)
                {
                    const device sfr *x = F + P.aX0 + 4*n;
                    const sfr dx = ox + ((ii==i+a) ? x[0] : 1-x[0])*wx;
                    const sfr dy = oy + ((jj==j+b) ? x[1] : 1-x[1])*wy;
                    const sfr dz = oz + ((kk==k+e) ? x[2] : 1-x[2])*wz;
                    const sfr q = 1 - (dx*dx + dy*dy + dz*dz)/R2;

                    s = s + ((q>0) ? x[3]*(q*q*q) : 0);
                }
            }
        }
    }

    F[P.aOUT + g] = s;
}

CFK_INL void cfk_pdens(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    sfr s = 0;

    for(int a=-1; a<=1; ++a)
    for(int b=-1; b<=1; ++b)
    {
        const int ii = i+a;
        const int jj = j+b;

        if(ii<0 || ii>=P.knox || jj<0 || jj>=P.knoy)
        continue;

        const int col = ii*P.knoy+jj;

        if(cfk_pbelow(P,F,col,k+2)<=cfk_pbelow(P,F,col,k-1))
        continue;

        const int start = cfk_pstart(P,F,col);
        const cfk_v4 sx = cfk_pside(P,F,P.aN0,P.aP0,a,ii,0);
        const cfk_v4 sy = cfk_pside(P,F,P.aN1,P.aP1,b,jj,0);

    for(int e=-1; e<=1; ++e)
    {
        const int kk = k+e;

        if(kk<0 || kk>=P.knoz)
        continue;

        const int n0 = start + cfk_pbelow(P,F,col,kk);
        const int n1 = start + cfk_pbelow(P,F,col,kk+1);

        if(n1<=n0)
        continue;

        const cfk_v4 sz = cfk_pside(P,F,P.aN2,P.aP2,e,kk,0);

        for(int n=n0; n<n1; ++n)
        {
            const device sfr *x = F + P.aX0 + 4*n;

            s = s + x[3]*(cfk_phat(P,a,x[0],sx.x,sx.y)*cfk_phat(P,b,x[1],sy.x,sy.y)*cfk_phat(P,e,x[2],sz.x,sz.y));
        }
    }
    }

    F[P.aOUT + g] = s;
}

CFK_INL void cfk_ppair(CFK_TP P, int n, device sfr *F, const device cfk_u8 *B)
{
    const cfk_at p = cfk_pplace(P,F,n);
    device sfr *d = F + P.aYO + 4*n;
    device sfr *v = F + P.aDX + 12*n;

    for(int m=0; m<4; ++m)
    d[m] = 0;

    for(int m=0; m<3; ++m)
    v[m] = 0;

    if(F[P.aED + 6*n+2]<0)
    return;

    const int r = P.n56;
    const sfr re2 = F[P.aVI + (p.x.i*P.knoy + p.y.i)*P.knoz + p.z.i]*P.q0;
    sfr fx = 0;
    sfr fy = 0;
    sfr fz = 0;

    for(int a=-r; a<=r; ++a)
    {
        const int ii = cfk_pmir(p.x.i+a,P.knox);

        if((p.x.i+a<0 && P.i0==1) || (p.x.i+a>=P.knox && P.j0==1))
        continue;

        const sfr ox = cfk_plow(P,F,P.aN0,P.knox,p.x.i,a,p.x.s);
        const sfr wx = F[P.aN0 + ii+P.mg];

        for(int b=-r; b<=r; ++b)
        {
            const int jj = cfk_pmir(p.y.i+b,P.knoy);
            const sfr oy = cfk_plow(P,F,P.aN1,P.knoy,p.y.i,b,p.y.s);
            const sfr wy = F[P.aN1 + jj+P.mg];

            for(int e=-r; e<=r; ++e)
            {
                const int kk = cfk_pmir(p.z.i+e,P.knoz);
                const int n1 = cfk_pfirst(P,F,ii*P.knoy+jj,kk+1);
                const sfr oz = cfk_plow(P,F,P.aN2,P.knoz,p.z.i,e,p.z.s);
                const sfr wz = F[P.aN2 + kk+P.mg];
                const int same = (ii==p.x.i+a && jj==p.y.i+b && kk==p.z.i+e) ? 1 : 0;

                for(int m=cfk_pfirst(P,F,ii*P.knoy+jj,kk); m<n1; ++m)
                {
                    if(m==n && same==1)
                    continue;

                    const device sfr *x = F + P.aX0 + 4*m;
                    const sfr dx = (a==0) ? (x[0]-p.x.s)*wx : ox + ((ii==p.x.i+a) ? x[0] : 1-x[0])*wx;
                    const sfr dy = (b==0) ? (x[1]-p.y.s)*wy : oy + ((jj==p.y.i+b) ? x[1] : 1-x[1])*wy;
                    const sfr dz = (e==0) ? (x[2]-p.z.s)*wz : oz + ((kk==p.z.i+e) ? x[2] : 1-x[2])*wz;
                    const sfr r2 = dx*dx + dy*dy + dz*dz;

                    if(r2>=re2 || r2<=0)
                    continue;

                    const sfr t = 1 - r2/re2;
                    const sfr w = t*t*t/cfk_sqrt(r2);

                    fx = fx + w*dx;
                    fy = fy + w*dy;
                    fz = fz + w*dz;
                }
            }
        }
    }

    const sfr re = cfk_sqrt(re2);
    const sfr l = P.hlf*P.q1*re*cfk_sqrt(fx*fx + fy*fy + fz*fz);
    const sfr lm = P.hlf*P.quarter*re;
    const sfr f = -P.hlf*P.q1*re*((l>lm) ? lm/l : 1);

    const int row = ((P.k0==1 && p.x.i<r) || (P.nk==1 && p.x.i>=P.knox-r)) ? 1 : 0;

    if(cfk_pfree(P,B,p)==1 && row==0)
    {
        const cfk_at b = cfk_pwalk(P,F,p,f*fx,f*fy,f*fz);

        if(cfk_pfree(P,B,b)==1)
        {
        const cfk_v3 u0 = cfk_pvec(P,F,P.aU,P.aV,P.aW,p);
        const cfk_v3 u1 = cfk_pvec(P,F,P.aU,P.aV,P.aW,b);

        d[0] = f*fx;
        d[1] = f*fy;
        d[2] = f*fz;
        v[0] = u1.x-u0.x;
        v[1] = u1.y-u0.y;
        v[2] = u1.z-u0.z;
        return;
        }
    }

    d[0] = fx;
    d[1] = fy;
    d[2] = fz;
    d[3] = 1;
}

CFK_INL void cfk_pmobile(CFK_TP P, int n, device sfr *F, device cfk_u8 *B)
{
    const cfk_at a = cfk_pplace(P,F,n);

    B[P.bBAND + n] = 4;

    if(cfk_pfree(P,B,a)==0)
    {
    B[P.bBAND + n] = 10;
    return;
    }

    const sfr h = P.hlf*cfk_sqrt(F[P.aVI + (a.x.i*P.knoy + a.y.i)*P.knoz + a.z.i]);

    if(cfk_pval(P,F,P.aPHI,3,a).v<h)
    F[P.aED + 6*n+2] = -1 - F[P.aED + 6*n+2];
}
CFK_INL void cfk_pgo(CFK_TP P, int n, device sfr *F, device cfk_u8 *B)
{
    const device sfr *d = F + P.aYO + 4*n;

    B[P.bBAND + n] = 10;

    if(d[3]>0)
    return;

    const cfk_at a = cfk_pplace(P,F,n);
    const cfk_at b = cfk_pwalk(P,F,a,d[0],d[1],d[2]);
    const int di = b.x.i - a.x.i;
    const int dj = b.y.i - a.y.i;

    if(b.x.i<0 || b.x.i>=P.knox || b.y.i<0 || b.y.i>=P.knoy || b.z.i<0 || b.z.i>=P.knoz)
    return;

    if(b.x.s<0 || b.x.s>=1 || b.y.s<0 || b.y.s>=1 || b.z.s<0 || b.z.s>=1)
    return;

    if((b.x.i==0 && b.x.s<=0) || (b.y.i==0 && b.y.s<=0) || (b.z.i==0 && b.z.s<=0))
    return;

    if(di<-1 || di>1 || dj<-1 || dj>1)
    return;

    F[P.aX0 + 4*n] = b.x.s;
    F[P.aX0 + 4*n+1] = b.y.s;
    F[P.aX0 + 4*n+2] = b.z.s;
    F[P.aED + 6*n+1] = b.z.i;
    B[P.bBAND + n] = 3*(di+1) + dj+1;

    if(P.first==1)
    {
        device sfr *v = F + cfk_pvat(P,F,n);

        for(int m=0; m<3; ++m)
        v[m] = v[m] + F[P.aDX + 12*n+m];
    }
}

CFK_INL int cfk_pnew(CFK_TP P, const device sfr *F, int c)
{
    return P.ni + int(F[P.aRY + c]);
}

CFK_INL void cfk_pleave(CFK_TP P, int c, device sfr *F, const device cfk_u8 *B)
{
    const int n0 = cfk_pfirst(P,F,c,0);
    const int n1 = cfk_pfirst(P,F,c,P.knoz);
    int m = 0;

    for(int n=n0; n<n1; ++n)
    {
        const int go = B[P.bBAND + n];

        if(go<9 && go!=4)
        {
        F[P.aWX + n0+m] = n-n0;
        m = m+1;
        }
    }

    F[P.aWY + c] = m;
}

CFK_INL void cfk_pcount(CFK_TP P, int c, device sfr *F, const device cfk_u8 *B)
{
    device sfr *o = F + P.aTY + c*(P.knoz+1);
    const int i = c/P.knoy;
    const int j = c%P.knoy;

    for(int k=0; k<=P.knoz; ++k)
    o[k] = 0;

    for(int a=-1; a<=1; ++a)
    for(int b=-1; b<=1; ++b)
    {
        if(i+a<0 || i+a>=P.knox || j+b<0 || j+b>=P.knoy)
        continue;

        const int e = c + a*P.knoy + b;
        const int go = 3*(1-a) + 1-b;
        const int n0 = cfk_pfirst(P,F,e,0);
        const int nm = (e==c) ? cfk_pfirst(P,F,e,P.knoz)-n0 : int(F[P.aWY + e]);

        for(int m=0; m<nm; ++m)
        {
            const int n = n0 + ((e==c) ? m : int(F[P.aWX + n0+m]));

            if(B[P.bBAND + n]==go)
            {
            const int k = int(F[P.aED + 6*n+1]);
            o[k+1] = o[k+1] + 1;
            }
        }
    }

    if(P.first==1)
    for(int n=cfk_pnew(P,F,c); n<cfk_pnew(P,F,c+1); ++n)
    {
    const int k = int(F[P.aED + 6*n+1]);
    o[k+1] = o[k+1] + 1;
    }

    sfr s = 0;

    for(int k=1; k<=P.knoz; ++k)
    {
    const sfr m = o[k];
    o[k] = s;
    s = s + m;
    }

    F[P.aTZ + c] = s;
}

CFK_INL void cfk_ptake(CFK_TP P, int c, int n, int start, device sfr *F)
{
    const int k = int(F[P.aED + 6*n+1]);
    const int w = P.aTY + c*(P.knoz+1) + k+1;
    const int m = start + int(F[w]);

    F[w] = F[w] + 1;
    F[P.aSY + 6*m] = c;
    F[P.aSY + 6*m+1] = k;
    F[P.aSY + 6*m+2] = n/4096;
    F[P.aSY + 6*m+3] = n%4096;
}

CFK_INL void cfk_pcopy(CFK_TP P, int m, device sfr *F, const device cfk_u8 *B)
{
    device sfr *c = F + P.aSY + 6*m;
    const int n = int(c[2])*4096 + int(c[3]);

    for(int d=0; d<4; ++d)
    F[P.aSX + 4*m+d] = F[P.aX0 + 4*n+d];

    for(int d=2; d<6; ++d)
    c[d] = F[P.aED + 6*n+d];
}

CFK_INL void cfk_pwater(CFK_TP P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int c = g/P.knoz;
    const int k = g%P.knoz;
    const int n1 = cfk_pfirst(P,F,c,k+1);
    sfr s = 0;

    for(int n=cfk_pfirst(P,F,c,k); n<n1; ++n)
    s = s + F[P.aX0 + 4*n+3];

    F[P.aOUT + g] = s;
}

CFK_INL void cfk_pput(CFK_TP P, int c, device sfr *F, const device cfk_u8 *B)
{
    const int start = int(F[P.aTX + 2*c])*4096 + int(F[P.aTX + 2*c+1]);
    const int i = c/P.knoy;
    const int j = c%P.knoy;

    for(int a=-1; a<=1; ++a)
    for(int b=-1; b<=1; ++b)
    {
        if(i+a<0 || i+a>=P.knox || j+b<0 || j+b>=P.knoy)
        continue;

        const int e = c + a*P.knoy + b;
        const int go = 3*(1-a) + 1-b;
        const int n0 = cfk_pfirst(P,F,e,0);
        const int nm = (e==c) ? cfk_pfirst(P,F,e,P.knoz)-n0 : int(F[P.aWY + e]);

        for(int m=0; m<nm; ++m)
        {
            const int n = n0 + ((e==c) ? m : int(F[P.aWX + n0+m]));

            if(B[P.bBAND + n]==go)
            cfk_ptake(P,c,n,start,F);
        }
    }

    if(P.first==1)
    for(int n=cfk_pnew(P,F,c); n<cfk_pnew(P,F,c+1); ++n)
    cfk_ptake(P,c,n,start,F);
}
)

#undef device

//  the kernels: name
#define CFK_KERNELS(X) X(gslope) X(gterm) X(grho) X(grslope) X(gtermc) X(lshj) X(lscomb) X(djac) X(mpred) X(prow) X(pout) X(pvel) X(vrelax) X(gface) X(gwall) X(force) X(breini) X(krow) X(kwall) X(kjac) X(kdamp) X(kedv) X(kcopy) X(rsum) X(smark) X(slayer) X(scol) X(scon) X(sumax) X(ssor) X(sgrad) X(srow) X(sstate) X(pmove) X(pshift) X(pface) X(pfrac) X(pdens) X(ppair) X(pmobile) X(pgo) X(pleave) X(pcount) X(pput) X(pcopy) X(pwater) X(acopy)

enum cfk_kernel {
#define CFK_ENUM(name) CFK_##name,
CFK_KERNELS(CFK_ENUM)
#undef CFK_ENUM
CFK_N};

//  the parameters of a launch, in double; a backend converts them to its precision
struct cfd_host_par
{
    int imin=0, jmin=0, kmin=0, imax=0, jmax=0, kmax=0, si=0, sj=0;
    int knox=0, knoy=0, knoz=0, ulast=0, vlast=0, wlast=0, jdir=0, mg=0;
    int ipol=0, i0=0, j0=0, k0=0, ni=0, nj=0, nk=0, n56=0;
    int aF=0, aU=0, aV=0, aW=0, aPHI=0;
    int aSX=0, aSY=0, aSZ=0, aUC=0, aVC=0, aWC=0, aTX=0, aTY=0, aTZ=0, aOUT=0;
    int aDX=0, aDY=0, aDZ=0, aWX=0, aWY=0, aWZ=0;
    int bFLAG=0;
    int hls=0;
    int aRF=0, aRX=0, aRY=0, aRZ=0, aRTX=0, aRTY=0, aRTZ=0;
    int aPH0=0, aPHN=0, aCPH=0;
    int aNX=0, aNY=0, aNZ=0, aPX=0, aPY=0, aPZ=0;
    int aXP=0, aYP=0, aZP=0;
    int aQX=0, aQY=0, aQZ=0, aCX=0, aCY=0, aCZ=0, aIX=0, aIY=0, aIZ=0;
    int band=0, bBAND=0;
    double wpsi=0.0, weps=0.0;
    int aRK=0, first=0;
    double ak=0.0, bk=0.0;
    int aX0=0, aXI=0, aYO=0, aVI=0, aED=0, bM=0;
    int aN0=0, aN1=0, aN2=0, aP0=0, aP1=0, aP2=0;
    int dapp=0;
    double rdt=0.0;
    int pgr=0, aPG=0, aPGR=0;
    int rP=0, rD=0, rF=0, rU=0, rA=0, rsk=0, rsi=0, rhh=0;
    double gacc=0.0;
    double q0=0.0, q1=0.0, q2=0.0, q3=0.0, q4=0.0;     // numbers of one kernel (cfk_vrelax)
    double hdt=0.0, vn56=0.0;
    double psirho=0.0, f45=0.0, w1=0.0, w3=0.0, pi=0.0, dtu=0.0, rmin=0.0;
};

template<class PAR,class REAL> void cfk_par_from(PAR &Q,const cfd_host_par &H)
{
    Q.imin=H.imin; Q.jmin=H.jmin; Q.kmin=H.kmin; Q.imax=H.imax; Q.jmax=H.jmax; Q.kmax=H.kmax; Q.si=H.si; Q.sj=H.sj;
    Q.knox=H.knox; Q.knoy=H.knoy; Q.knoz=H.knoz; Q.ulast=H.ulast; Q.vlast=H.vlast; Q.wlast=H.wlast;
    Q.jdir=H.jdir; Q.mg=H.mg; Q.ipol=H.ipol;
    Q.i0=H.i0; Q.j0=H.j0; Q.k0=H.k0; Q.ni=H.ni; Q.nj=H.nj; Q.nk=H.nk; Q.n56=H.n56;
    Q.aF=H.aF; Q.aU=H.aU; Q.aV=H.aV; Q.aW=H.aW; Q.aPHI=H.aPHI;
    Q.aSX=H.aSX; Q.aSY=H.aSY; Q.aSZ=H.aSZ; Q.aUC=H.aUC; Q.aVC=H.aVC; Q.aWC=H.aWC;
    Q.aTX=H.aTX; Q.aTY=H.aTY; Q.aTZ=H.aTZ; Q.aOUT=H.aOUT;
    Q.aDX=H.aDX; Q.aDY=H.aDY; Q.aDZ=H.aDZ; Q.aWX=H.aWX; Q.aWY=H.aWY; Q.aWZ=H.aWZ;
    Q.bFLAG=H.bFLAG; Q.hls=H.hls;
    Q.aRF=H.aRF; Q.aRX=H.aRX; Q.aRY=H.aRY; Q.aRZ=H.aRZ; Q.aRTX=H.aRTX; Q.aRTY=H.aRTY; Q.aRTZ=H.aRTZ;
    Q.aPH0=H.aPH0; Q.aPHN=H.aPHN; Q.aCPH=H.aCPH;
    Q.aNX=H.aNX; Q.aNY=H.aNY; Q.aNZ=H.aNZ; Q.aPX=H.aPX; Q.aPY=H.aPY; Q.aPZ=H.aPZ;
    Q.hdt=REAL(H.hdt); Q.vn56=REAL(H.vn56); Q.hlf=REAL(0.5); Q.two=REAL(2.0);
    Q.quarter=REAL(0.25); Q.third=REAL(1.0/3.0);
    Q.psirho=REAL(H.psirho); Q.f45=REAL(H.f45); Q.w1=REAL(H.w1); Q.w3=REAL(H.w3);
    Q.pi=REAL(H.pi); Q.ipi=REAL(1.0/H.pi); Q.tiny=REAL(1.0e-20); Q.onep=REAL(1.0+1.0e-9);
    Q.dtu=REAL(H.dtu); Q.rmin=REAL(H.rmin);
    Q.aXP=H.aXP; Q.aYP=H.aYP; Q.aZP=H.aZP;
    Q.aQX=H.aQX; Q.aQY=H.aQY; Q.aQZ=H.aQZ; Q.aCX=H.aCX; Q.aCY=H.aCY; Q.aCZ=H.aCZ; Q.aIX=H.aIX; Q.aIY=H.aIY; Q.aIZ=H.aIZ;
    Q.band=H.band; Q.bBAND=H.bBAND;
    Q.wpsi=REAL(H.wpsi); Q.weps=REAL(H.weps);
    Q.aRK=H.aRK; Q.first=H.first; Q.ak=REAL(H.ak); Q.bk=REAL(H.bk);
    Q.aX0=H.aX0; Q.aXI=H.aXI; Q.aYO=H.aYO; Q.aVI=H.aVI; Q.aED=H.aED; Q.bM=H.bM;
    Q.aN0=H.aN0; Q.aN1=H.aN1; Q.aN2=H.aN2; Q.aP0=H.aP0; Q.aP1=H.aP1; Q.aP2=H.aP2;
    Q.rdt=REAL(H.rdt); Q.dapp=H.dapp; Q.gacc=REAL(H.gacc);
    Q.q0=REAL(H.q0); Q.q1=REAL(H.q1); Q.q2=REAL(H.q2); Q.q3=REAL(H.q3); Q.q4=REAL(H.q4);
    Q.pgr=H.pgr; Q.aPG=H.aPG; Q.aPGR=H.aPGR;
    Q.rP=H.rP; Q.rD=H.rD; Q.rF=H.rF; Q.rU=H.rU; Q.rA=H.rA; Q.rsk=H.rsk; Q.rsi=H.rsi; Q.rhh=H.rhh;
}

//  the work items of a launch
inline long cfk_items(int kernel,const cfd_host_par &H)
{
    if(kernel==CFK_gslope || kernel==CFK_grho || kernel==CFK_grslope || kernel==CFK_smark || kernel==CFK_pface)
    return long(H.ni)*H.nj*H.nk;

    if(kernel==CFK_gface || kernel==CFK_gwall || kernel==CFK_force || kernel==CFK_breini || kernel==CFK_kwall || kernel==CFK_kcopy || kernel==CFK_pout
       || kernel==CFK_pmove || kernel==CFK_pshift || kernel==CFK_ppair || kernel==CFK_pmobile || kernel==CFK_pgo || kernel==CFK_pcopy
       || kernel==CFK_pfrac || kernel==CFK_acopy)
    return long(H.ni);

    if(kernel==CFK_srow)
    return long(H.knox);

    if(kernel==CFK_sstate)
    return 1;

    if(kernel==CFK_rsum || kernel==CFK_scol || kernel==CFK_scon || kernel==CFK_sumax || kernel==CFK_ssor || kernel==CFK_sgrad
       || kernel==CFK_pleave || kernel==CFK_pcount || kernel==CFK_pput)
    return long(H.knox)*H.knoy;

    return long(H.knox)*H.knoy*H.knoz;
}

//  the kernels in loops on the CPU (the reference device), in both precisions: work items g0 .. g1-1
#define CFK_HOST_LOOPS                                                                       \
inline void cfk_run(int kernel,const cfk_par &P,sfr *F,cfk_u8 *B,long g0,long g1)            \
{                                                                                            \
    switch(kernel)                                                                           \
    {                                                                                        \
    case CFK_gslope: for(long g=g0;g<g1;++g) cfk_gslope(P,int(g),F,B); break;                \
    case CFK_gterm:  for(long g=g0;g<g1;++g) cfk_gterm(P,int(g),F,B); break;                 \
    case CFK_grho:   for(long g=g0;g<g1;++g) cfk_grho(P,int(g),F,B); break;                  \
    case CFK_grslope: for(long g=g0;g<g1;++g) cfk_grslope(P,int(g),F,B); break;              \
    case CFK_gtermc: for(long g=g0;g<g1;++g) cfk_gtermc(P,int(g),F,B); break;                \
    case CFK_lshj:   for(long g=g0;g<g1;++g) cfk_lshj(P,int(g),F,B); break;                  \
    case CFK_lscomb: for(long g=g0;g<g1;++g) cfk_lscomb(P,int(g),F,B); break;                \
    case CFK_djac:   for(long g=g0;g<g1;++g) cfk_djac(P,int(g),F,B); break;                  \
    case CFK_mpred:  for(long g=g0;g<g1;++g) cfk_mpred(P,int(g),F,B); break;                 \
    case CFK_prow:   for(long g=g0;g<g1;++g) cfk_prow(P,int(g),F,B); break;                  \
    case CFK_pout:   for(long g=g0;g<g1;++g) cfk_pout(P,int(g),F,B); break;                  \
    case CFK_pvel:   for(long g=g0;g<g1;++g) cfk_pvel(P,int(g),F,B); break;                  \
    case CFK_vrelax: for(long g=g0;g<g1;++g) cfk_vrelax(P,int(g),F,B); break;                \
    case CFK_gface:  for(long g=g0;g<g1;++g) cfk_gface(P,int(g),F,B); break;                 \
    case CFK_gwall:  for(long g=g0;g<g1;++g) cfk_gwall(P,int(g),F,B); break;                 \
    case CFK_force:  for(long g=g0;g<g1;++g) cfk_force(P,int(g),F,B); break;                 \
    case CFK_breini: for(long g=g0;g<g1;++g) cfk_breini(P,int(g),F,B); break;                \
    case CFK_krow:    for(long g=g0;g<g1;++g) cfk_krow(P,int(g),F,B); break;                   \
    case CFK_kwall:   for(long g=g0;g<g1;++g) cfk_kwall(P,int(g),F,B); break;                  \
    case CFK_kjac:    for(long g=g0;g<g1;++g) cfk_kjac(P,int(g),F,B); break;                   \
    case CFK_kdamp:   for(long g=g0;g<g1;++g) cfk_kdamp(P,int(g),F,B); break;                  \
    case CFK_kedv:    for(long g=g0;g<g1;++g) cfk_kedv(P,int(g),F,B); break;                   \
    case CFK_kcopy:   for(long g=g0;g<g1;++g) cfk_kcopy(P,int(g),F,B); break;                  \
    case CFK_acopy:   for(long g=g0;g<g1;++g) cfk_acopy(P,int(g),F,B); break;                  \
    case CFK_rsum:   for(long g=g0;g<g1;++g) cfk_rsum(P,int(g),F,B); break;                  \
    case CFK_smark: for(long g=g0;g<g1;++g) cfk_smark(P,int(g),F,B); break;                  \
    case CFK_slayer: for(long g=g0;g<g1;++g) cfk_slayer(P,int(g),F,B); break;                \
    case CFK_scol: for(long g=g0;g<g1;++g) cfk_scol(P,int(g),F,B); break;                    \
    case CFK_scon: for(long g=g0;g<g1;++g) cfk_scon(P,int(g),F,B); break;                    \
    case CFK_sumax: for(long g=g0;g<g1;++g) cfk_sumax(P,int(g),F,B); break;                  \
    case CFK_ssor: for(long g=g0;g<g1;++g) cfk_ssor(P,int(g),F,B); break;                    \
    case CFK_sgrad: for(long g=g0;g<g1;++g) cfk_sgrad(P,int(g),F,B); break;                  \
    case CFK_srow: for(long g=g0;g<g1;++g) cfk_srow(P,int(g),F,B); break;                    \
    case CFK_sstate: for(long g=g0;g<g1;++g) cfk_sstate(P,int(g),F,B); break;                \
    case CFK_pmove: for(long g=g0;g<g1;++g) cfk_pmove(P,int(g),F,B); break;                  \
    case CFK_pshift: for(long g=g0;g<g1;++g) cfk_pshift(P,int(g),F,B); break;                \
    case CFK_pface: for(long g=g0;g<g1;++g) cfk_pface(P,int(g),F,B); break;                  \
    case CFK_pfrac: for(long g=g0;g<g1;++g) cfk_pfrac(P,int(g),F,B); break;                  \
    case CFK_pdens: for(long g=g0;g<g1;++g) cfk_pdens(P,int(g),F,B); break;                  \
    case CFK_ppair: for(long g=g0;g<g1;++g) cfk_ppair(P,int(g),F,B); break;                  \
    case CFK_pmobile: for(long g=g0;g<g1;++g) cfk_pmobile(P,int(g),F,B); break;              \
    case CFK_pgo: for(long g=g0;g<g1;++g) cfk_pgo(P,int(g),F,B); break;                      \
    case CFK_pleave: for(long g=g0;g<g1;++g) cfk_pleave(P,int(g),F,B); break;                \
    case CFK_pcopy: for(long g=g0;g<g1;++g) cfk_pcopy(P,int(g),F,B); break;                  \
    case CFK_pwater: for(long g=g0;g<g1;++g) cfk_pwater(P,int(g),F,B); break;                \
    case CFK_pcount: for(long g=g0;g<g1;++g) cfk_pcount(P,int(g),F,B); break;                \
    case CFK_pput: for(long g=g0;g<g1;++g) cfk_pput(P,int(g),F,B); break;                    \
    default: break;                                                                          \
    }                                                                                        \
}

namespace cfk32 { CFK_HOST_LOOPS }
namespace cfk64 { CFK_HOST_LOOPS }

#endif
