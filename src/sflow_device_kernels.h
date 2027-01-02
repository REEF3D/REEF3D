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

#ifndef SFLOW_DEVICE_KERNELS_H_
#define SFLOW_DEVICE_KERNELS_H_

#include <cmath>

//  The kernels of the SFLOW device path (N 60): the explicit hydrostatic
//  stage with wetting and drying, written once and compiled three times
//  (the pattern of reefmg_device_kernels.h):
//
//    - as Metal Shading Language for the Apple GPU (N 60 1): the text
//      below, stringified into sfl_kernel_source and compiled at run time
//      (sflow_device_metal.cpp adds the entry points),
//    - as C++ in namespace sfk32 (sfr = float): the reference device
//      (N 60 2), the same arithmetic in plain loops on the CPU,
//    - as C++ in namespace sfk64 (sfr = double): the same scheme in double
//      (N 60 3), which agrees with the CPU path to round-off and so tells a
//      difference of the scheme from a difference of the precision.
//
//  The text stays inside the common subset of C++ and MSL: int, sfr,
//  sfl_u8, structs, no long, no double, no library calls, no preprocessor
//  directives.  Literals carry the suffix f (exact in double, except the
//  thresholds 1.0e-10f, 1.0e10f and 1.0e20f, where it does not matter).
//  sfr, sfl_u8, sfl_sqrt, sfl_cbrt, sfl_exp, sfl_log and SFL_INL are defined outside the text.
//
//  The scheme is the one of sflow_momentum_func::stage for A 210 2/3,
//  A 220 0, A 211 4 with A 213 1 (WENO-Z), A 225 1 (HLL), A 218 0/1,
//  A 243 0/1/2 on one Cartesian grid with closed or open edges (B 520
//  methods 3-6):
//  sflow_reconstruct_weno (reconstruct_x/_y with the dry-stencil codes of
//  prepare, reconstruct_WL), sflow_eta::wetdry_fluxes, sflow_signal_speed,
//  sflow_HLL (flux_HLL, the wall faces of flux_bc, divergence),
//  sflow_pressure::bedslope, sflow_eta (positivity_limit, update, wetdry),
//  sflow_rough_manning::factor, the momentum update of the stage, velcalc
//  and the ghost cells of walls and open edges (vel_bc, ghostcells,
//  iowave::sflow_open_edges), the Coriolis force (met_forcing).
//
//  What differs from the CPU code, by design:
//    - A face does everything at once: the dry-stencil codes, eight WENO5
//      values, the face depths, the signal speeds and the three HLL fluxes,
//      from the cell arrays to the flux arrays.  No face states are stored:
//      the GPU shares the memory bandwidth with the CPU, so the work per byte
//      moved has to be high.
//    - eta, the deviation from still water, is the prognostic level, held as
//      two floats (level, round-off carried: mode bit 1).  The water depth
//      (eta + depth) + carried is then exact to the last digit of the DEPTH
//      also where the bed lies far above or below the still water level - the
//      film of a dry cell on a hill, a millimetre of tide on 1000 m.
//    - mode bit 0: the dissipation of the mass flux from the difference of
//      the face levels, eta_r - eta_l, instead of the difference of the face
//      depths (eta_r + d) - (eta_l + d), which in single precision loses the
//      digits of a small wave on deep water (7 % of a 1 mm wave on 1000 m).
//    - The stage updates are increments on the stage state,
//      out = s + (a (0 - s) + (1-a)(...)): 1 - a is not exact in single
//      precision, and a u0 + (1-a) us would scale a steady flow by 1 + 3e-8
//      every step.
//
//  Layout: three halo cells, j fastest: q = (i+3)*nj + j+3, nj = ny+6 (the
//  layout of the slices on one rank).  The flux of the x-face between i and
//  i+1 is stored at cell i (i = -1 .. nx-1), of the y-face between j and j+1
//  at cell j.
//
//  One work item each (grid: fast index, slow index):
//    sfl_xface    one x-face: FEx, FUx, FVx                   (ny, nx+1)
//    sfl_yface    one y-face: FEy, FUy, FVy                   (ny+1, nx)
//    sfl_limit    one cell: the factor of its outflow         (ny, nx)
//    sfl_eta      one cell: eta of the stage output           (ny, nx)
//    sfl_wetdry_a one cell: wet or dry by its depth and its neighbours
//    sfl_wetdry_b one cell: isolated wet cells, the film of a cell that dried
//    sfl_mom      one cell: UH, VH of the stage output, U, V  (ny, nx)
//    sfl_dry      one cell: no momentum in a dry cell          (ny, nx)
//    sfl_edge_x   ghost cells of the west and east edge: a wall or an
//                 open edge                                   (ny, 3)
//    sfl_edge_y   the same south and north                    (3, nx)
//    sfl_reduce   SFL_RB cells of a row: largest Courant term, largest
//                 velocities, values that are not finite      (nb, nx)

#define SFL_INL inline __attribute__((always_inline))

//  the work items of one group wait for each other (sfl_launch::one): Metal threadgroup_barrier; on the host one work
//  item does all of a kernel, nothing to wait for
#define SFL_BARRIER()

//  cells per work item of sfl_reduce
#define SFL_RB 64

#define SFL_DEVICE_SOURCE(...)                                               \
    static const char *const sfl_kernel_source = #__VA_ARGS__;               \
    namespace sfk32 { typedef float sfr; typedef unsigned char sfl_u8;       \
                      SFL_INL sfr sfl_sqrt(sfr x){return std::sqrt(x);}      \
                      SFL_INL sfr sfl_exp(sfr x){return std::exp(x);}        \
                      SFL_INL sfr sfl_log(sfr x){return std::log(x);}        \
                      SFL_INL sfr sfl_cbrt(sfr x){return std::cbrt(x);}      \
                      __VA_ARGS__ }                                          \
    namespace sfk64 { typedef double sfr; typedef unsigned char sfl_u8;      \
                      SFL_INL sfr sfl_sqrt(sfr x){return std::sqrt(x);}      \
                      SFL_INL sfr sfl_exp(sfr x){return std::exp(x);}        \
                      SFL_INL sfr sfl_log(sfr x){return std::log(x);}        \
                      SFL_INL sfr sfl_cbrt(sfr x){return std::pow(x,1.0/3.0);} \
                      __VA_ARGS__ }

#define device

SFL_DEVICE_SOURCE(

struct sfl_par
{
    int nx, ny, nj;
    int mode;            // bit 0: mass-flux dissipation from eta, bit 1: eta as two floats
    int a243;            // wetting and drying, as A 243
    int fric;            // Manning friction (A 218 1)
    int rb;              // cells per work item of sfl_reduce
    int cor;             // Coriolis force (W 211)
    int oxm, oxp;        // open edges (B 520 methods 3-6) at x-, x+ ...
    int oym, oyp;        // ... y-, y+; 0: a wall; 2: the inflow side of B 60 (as 1: the state of the ghost cells from
                         // the host), 3: its outflow side (the velocities of zero gradient, not into the grid:
                         // vel_bc with outflow_clip)
    int pass;            // sfl_edge_x/_y: 0 all, 1 the level only, 2 velocities and momenta only
    int nofilm;          // sfl_wetdry_b: the flags only, the level of a dried cell stays (semi-implicit step)
    int first;           // semi-implicit step: the first one (no face discharges, no time levels yet)
    int hox, hoy;        // semi-implicit step: fourth-order operators in x, y (uniform spacing)
    int lx, ly, lj, lg;  // eta solve: cells, row length and ghost width of the level of the launch
    int j2, g2;          // eta solve: row length and ghost width of the other level (transfers)
    int col, slot, nb;   // eta solve: colour of a half sweep, scalar slot, partial sums per row
    sfr g, dt, a;        // a: weight of the state at the start of the step (RK2: 0, 1/2; RK3: 0, 3/4, 1/3)
    sfr a244, a531, psi;
    sfr wdc, eps;        // wetting criterion (A 244) and its margin (sflow_eta)
    sfr th, r, a232;     // semi-implicit step: theta (A 227), dt/dt_old, thin water depth (A 232)
    sfr stc, fts;        // SSP-RK predictors: the part of the step a stage state is at (time levels, fast flow)
    sfr ff, ffm;         // factor of the advective limit of the time step, and the one of fast flow
    int fast;            // stage state of fast flow (A 236), 0 off
    int nh;              // non-hydrostatic pressure: 0, or A 220 (2, 3)
    int hq, lap;         // ... depth of its face terms at t^{n+1/2}; face kernels with the A 220 3 term
    int dw, ngl;         // dry land next to deep water as a wall (A 221 2); entries of the ghost list of the solids
    int ship, dc;        // the ship pressure (X 10 3): its level sps in the gravity term; A 212 2: the component (1 u, 2 v)
    int ncc, ndg;        // the cells of the grid: the stride of the 18 planes of the coefficients of the coupled solve (NHA_CC);
                         // the corner copies after the ghost list (sfl_solid_ghost_e)
    int xbeach, xps;     // the explicit step with the non-hydrostatic pressure: a numerical beach; the explicit step with the
                         // ship pressure of X 402 1 (sps = -pbh in the pre-balanced HLL fluxes, sflow_momentum_func::reconstruct)
    int xfd, nhm;        // the explicit step with the implicit diffusion A 212 2: its increments of the momenta in fdx, fdy
                         // (and the stage vertical momentum after it in the non-hydrostatic step); FGMRES(m) of the
                         // coupled solve: m (its state on the device after the m+16 scalars of NHA_SC, nhs_gini)
    sfr cwn, adisp;      // ... 1.5/alpha, alpha (A 224)
    sfr bdisp, c;        // ... (alpha - 1)/3; factor of nhs_add
    sfr kw, nu;          // ... 2 pi/10: wave number of a wave of 10 cells times dx (its limit of the time step); A 212 2: W 2
    sfr lvo, lvl;        // the explicit step: the level of the outflow sides (F 50 2/3) in two numbers
    sfr ctol, cpad;      // the conjugate gradients of the explicit step: the square of their relative tolerance, 0 off (the
                         // iterations after convergence leave x and r as they are, sil_xr)
    int ngen, gsw;       // the relaxation wave generation (B 98 2): the cells of its zone; what it relaxes (1 the level,
                         // 2 u, 4 v, 8 w; sfl_gen_eta, sfl_gen_mom); 16 x-, 32 x+, 64 y-, 128 y+: an inflow side with
                         // the relaxation zone, its velocities of zero gradient (vel_bc: neumann for B 98 2, not
                         // mirrored at a wall)
    sfr gr, gpad;        // ... the ramp of the step (iowave::ramp)
    int gwm, gwl;        // ... a first-order irregular wave the device evaluates (sis_gwave): its components, 0 the
                         // targets come from the host; the levels of the mean over the depth (B 160)
    sfr gwd, gwpad;      // ... the still water depth
    int curv, nst;       // hydraulic structures (A 238 1): the faces of their list; a curvilinear grid (G 50): the faces in the frame of their normals, the metric of the cells
                         // and faces in met (7 numbers per cell: SX1 SY1 LEN1 SX2 SY2 LEN2 AREA2D, sflow_curv)
    int io, fall;        // in- and outflow (B 60): the Froude limiter 0.1 A 531 in thin water (below A 232) next to a dry
                         // cell (velcalc); the outflow sides take the level of F 50 2/3 in every stage (ioflow_f::
                         // waterlevel2D); fall 1: the semi-implicit step, a cell of an outflow side whose bed is at or
                         // above that level (depth at most A 244) is a free outfall and keeps its level (sfl_outlevel)
    int tg, nlv;         // the kernels of one group of work items (sfl_launch::one): the work items of the group (1 on
                         // the host; the backend sets it), the levels of the coarse part of a V cycle in one launch
    int nnu, nnc;        // ... the sweeps of the multigrid of the coupled solve before and after a coarser level, and
                         // on its coarsest level
    int gno, gnpad;      // curvilinear grid: the first normal of the single copies of the solid ghost cells in gn (SIA_GN)
    int mw, mwpad;       // W 200 (met_forcing): bit 0 the wind stress, bit 1 the air pressure gradient (bit 2: wvf, bit 3: the
                         // friction of a hull, X 10 3 with A 218 1), from fc (SFA_FC: f,
                         // Tx, Ty, Gx, Gy per cell, set by the host at the start of every step: sflow_device::met_set)
    int mev, mlaw;       // ... 1: evaluated on the device from the file of W 200 2 (sis_mcell, sis_mgrad); the drag law
    int mnw, mcurv;      // ... the nodes of the window of a record; 1 the gradient on a curvilinear grid
    sfr mtw, mra;        // ... the weight of the second record in time; the ramp times rho_a/rho_w (the stress)
    sfr mrp, mcap;       // ... the ramp over rho_w (the pressure gradient); the cap of the drag (W 213)
    sfr mflo, mfpad;     // ... the floor of the drag (W 214)
    int a246, a248;      // wave breaking (sflow_eta::breaking) with the non-hydrostatic pressure: 0 off, 1 the rise of the
                         // level, 2 its slope as well; 1 the flags persist (breaking_persist)
    sfr a247, a249;      // ... the rise over sqrt(g h) that starts it, and the one that ends it
    sfr a355, dxm;       // ... the slope of the level (A 246 2) over 2 dxm
    int wvf, mzf;        // REEF3D::SEASTATE (A 750): bit 0 the wave force (added to fc 1, 2: sfx_wvf, bit 2 of mw), bit 1 the
                         // Stokes mass source -div(M) (A 751 2), bit 2 the roughness of the sea state (W 207 7; mzf W 229)
    sfr wvr, mzc;        // ... the ramp (A 752); the cap of the drag of W 207 7 (W 228)
    sfr nub, bg;         // ... the viscosity of a breaking cell in the diffusion A 212 2 (A 246 2: A 250, else 0); 9.81
    int rig, brl;        // X 402 2/3, the explicit step: a rigid hull on the water, its draft lid in the wave speeds;
                         // A 248 1: the mark of the breaking cells of the stage (sfx_brk), 2, 3, ... (else 1)
    sfr adis, adpad;     // the semi-implicit step: the mass flux dissipation of fast flow (A 231), 0 off
    int tu, tud;         // the turbulence model (A 260; sflow_device_turb_kernels.h); its launch: stu_alg, stu_dexp, ...
    int tup;             // ... the second pass of the k-eps model
    int bri;             // the explicit step: a free outfall at the outflow side of B 60 (F 50 2/3; sflow_HLL: brink_flux)
    int nux, nuxpad;     // the explicit diffusion A 212 1: the breaking viscosity up to the limit of the step (stu_nuf)
    int ewt, thg;        // cells at an edge whose given level lies above their bed (SFA_EWT): 1 the explicit, 2 the semi-implicit step;
                         // the semi-implicit step: theta of the gravity term in fast flow (SIA_THG): 0 off, 1 A 210 11, 2 A 210 12/13
    sfr nbf, nbpad;      // the semi-implicit step: the weights of the beach to this power (sflow_momentum_SI::beach_factor)
    sfr sgq, sge;        // subgrid bathymetry (A 237 1): the discharge a face has a direction from, the slope of the volume below
                         // the lowest point of a cell (sflow_subgrid: sub_eps)
    int vg, vgpad;       // vegetation (A 239 1): where its values start behind the bed roughness (SFA_KS2, SIA_KS), 3 per
                         // cell: 1/2 C_D m D [1/m], height, 1 for the depth mean speed at the plants; 0 without
    int hyd, sht;        // REEF3D::HYDRO (sflow_device_hydro.cpp): 1 rain and sources (SFA_HSR, 2 numbers per cell: 1 in the
                         // fluid, the source rate without the uniform rain); 1 its treatment of thin sheet flow
                         // (hydro_sflow::wetting)
    int nwl, tlv;        // ... the sheets in the semi-implicit step: 1 no wall sides (sflow_momentum_SI::wall: A 210 12/13
                         // without the time levels tl12); 0 no time levels (tlev)
    int inf, hsg;        // ... the infiltration (R 30); on the subgrid bathymetry (A 237 1) 1, 2 with losses
    sfr hrr, hev;        // ... the uniform rain and the evaporation (R 20) [m/s]
    sfr hop, hof;        // ... the depth above which a face opens; the film of A 244 with the round-off of the level
};

//  the source rate of cell q (hydro_sflow::S)
SFL_INL sfr sfl_hsrc(const sfl_par P, const device sfr *hsr, int q)
{
    return P.hrr*hsr[2*q] + hsr[2*q+1];
}

//  resistance of bed and plants (vegetation_law::resistance)
SFL_INL sfr sfl_veg_law(sfr cb, sfr h, sfr K, sfr hv, int plain)
{
    if(K<=0.0f || hv<=0.0f || h<=0.0f)
    return cb;

    if(h<=hv || plain==1)
    return cb + K*(h<hv ? h : hv);

    const sfr r = 1.0f/sfl_sqrt(cb + K*hv) + sfl_log(h/hv)*(5.0f/2.0f);
    const sfr c = 1.0f/(r*r);
    return c>cb ? c : cb;
}

//  ... of the cell q, of the face between q and qr (sflow_vegetation::cell, ::face); ks the array with the bed roughness
SFL_INL sfr sfl_veg_cell(const sfl_par P, const device sfr *ks, int q, sfr cb, sfr h)
{
    const int o = P.vg + 3*q;
    return sfl_veg_law(cb,h,ks[o],ks[o+1],ks[o+2]>0.5f ? 1 : 0);
}

SFL_INL sfr sfl_veg_face(const sfl_par P, const device sfr *ks, int q, int qr, sfr cb, sfr h)
{
    const int o = P.vg + 3*q, r = P.vg + 3*qr;
    const sfr k = ks[o] + ks[r];

    if(k<=0.0f)
    return cb;

    return sfl_veg_law(cb,h,0.5f*k,(ks[o]*ks[o+1] + ks[r]*ks[r+1])/k,ks[o]*ks[o+2] + ks[r]*ks[r+2]>0.5f*k ? 1 : 0);
}

SFL_INL int sfl_q(int i, int j, int nj)
{
    return (i+3)*nj + j+3;
}

SFL_INL sfr sfl_min(sfr a, sfr b){return a<b ? a : b;}
SFL_INL sfr sfl_max(sfr a, sfr b){return a>b ? a : b;}
SFL_INL sfr sfl_abs(sfr a){return a<0.0f ? -a : a;}

//  water depth of a cell: level (two floats) and still water depth
SFL_INL sfr sfl_wl(sfr eh, sfr el, sfr d)
{
    return sfl_max((eh + d) + el,0.0f);
}

//  WENO5 with the WENO-Z weights (weno_weights_zt, type 1), left state of a
//  face: q3 is the cell left of it.  c: the 18 coefficients of the state (9
//  smoothness, 3 linear weights, 6 of the candidates, the order of
//  sflow_weno5), coefficient k of face o at c[o + k*cs] (one array per
//  coefficient, as ytab of sflow_reconstruct_weno).  code
//  (sflow_reconstruct_weno::prepare): 1 the cell value, 2 the central
//  stencil alone, 3 the cell value (the face next to the dry cell) or the
//  stencil away from the dry cell within the two values of the face, 4 the
//  same for a dry cell on the other side
SFL_INL sfr sfl_between(sfr a, sfr b, sfr f)
{
    return sfl_min(sfl_max(f,sfl_min(a,b)),sfl_max(a,b));
}

SFL_INL sfr sfl_weno_l(sfr q1, sfr q2, sfr q3, sfr q4, sfr q5, const device sfr *c, int o, int cs, int code, sfr psi)
{
    const sfr dq12 = q1 - q2;
    const sfr dq23 = q2 - q3;
    const sfr dq32 = q3 - q2;
    const sfr dq34 = q3 - q4;
    const sfr dq43 = q4 - q3;
    const sfr dq54 = q5 - q4;

    const sfr is1 = c[o+0*cs]*dq54*dq54 + c[o+1*cs]*dq54*dq34 + c[o+2*cs]*dq34*dq34;
    const sfr is2 = c[o+3*cs]*dq23*dq23 + c[o+4*cs]*dq43*dq23 + c[o+5*cs]*dq43*dq43;
    const sfr is3 = c[o+6*cs]*dq12*dq12 + c[o+7*cs]*dq32*dq12 + c[o+8*cs]*dq32*dq32;

    const sfr tau = sfl_abs(is1 - is3);
    const sfr r1 = tau/(is1 + psi);
    const sfr r2 = tau/(is2 + psi);
    const sfr r3 = tau/(is3 + psi);
    const sfr a1 = c[o+9*cs]*(1.0f + r1*r1);
    const sfr a2 = c[o+10*cs]*(1.0f + r2*r2);
    const sfr a3 = c[o+11*cs]*(1.0f + r3*r3);
    const sfr inv = 1.0f/(a1 + a2 + a3);

    const sfr v1 = q4 + c[o+12*cs]*dq34 - c[o+13*cs]*dq54;
    const sfr v2 = q3 + c[o+14*cs]*dq43 - c[o+15*cs]*dq23;
    const sfr v3 = q2 + c[o+16*cs]*dq12 + c[o+17*cs]*dq32;

    const sfr w = (a1*inv)*v1 + (a2*inv)*v2 + (a3*inv)*v3;

    return code==0 ? w : (code==2 ? v2 : (code==4 ? sfl_between(q3,q4,v1) : q3));
}

//  right state: q3 is the cell right of the face
SFL_INL sfr sfl_weno_r(sfr q1, sfr q2, sfr q3, sfr q4, sfr q5, const device sfr *c, int o, int cs, int code, sfr psi)
{
    const sfr dq12 = q1 - q2;
    const sfr dq23 = q2 - q3;
    const sfr dq32 = q3 - q2;
    const sfr dq34 = q3 - q4;
    const sfr dq43 = q4 - q3;
    const sfr dq54 = q5 - q4;

    const sfr is1 = c[o+0*cs]*dq54*dq54 + c[o+1*cs]*dq54*dq34 + c[o+2*cs]*dq34*dq34;
    const sfr is2 = c[o+3*cs]*dq23*dq23 + c[o+4*cs]*dq43*dq23 + c[o+5*cs]*dq43*dq43;
    const sfr is3 = c[o+6*cs]*dq12*dq12 + c[o+7*cs]*dq32*dq12 + c[o+8*cs]*dq32*dq32;

    const sfr tau = sfl_abs(is1 - is3);
    const sfr r1 = tau/(is1 + psi);
    const sfr r2 = tau/(is2 + psi);
    const sfr r3 = tau/(is3 + psi);
    const sfr a1 = c[o+9*cs]*(1.0f + r1*r1);
    const sfr a2 = c[o+10*cs]*(1.0f + r2*r2);
    const sfr a3 = c[o+11*cs]*(1.0f + r3*r3);
    const sfr inv = 1.0f/(a1 + a2 + a3);

    const sfr v1 = q4 + c[o+12*cs]*dq34 + c[o+13*cs]*dq54;
    const sfr v2 = q3 + c[o+14*cs]*dq23 - c[o+15*cs]*dq43;
    const sfr v3 = q2 + c[o+16*cs]*dq32 - c[o+17*cs]*dq12;

    const sfr w = (a1*inv)*v1 + (a2*inv)*v2 + (a3*inv)*v3;

    return code==0 ? w : (code==2 ? v2 : (code==3 ? sfl_between(q2,q3,v3) : q3));
}

//  the HLL flux of a face: signal speeds, physical fluxes, the jump qr - ql
//  of the conserved variable (sflow_hll_face)
SFL_INL sfr sfl_hll(sfr sl, sfr sr, sfr fl, sfr fr, sfr dq)
{
    sfr den = sr - sl;
    den = sfl_abs(den)>1.0e-10f ? den : 1.0e10f;
    const sfr f = (sr*fl - sl*fr + sr*sl*dq)/den;

    return sl>=0.0f ? fl : (sr<=0.0f ? fr : f);
}

struct sfl_speeds {sfr sl, sr;};

//  sflow_signal_speed: wet / dry states of the two cells of the face (the
//  flags are 0 or 1)
SFL_INL sfl_speeds sfl_signal(sfr uL, sfr uR, sfr DL, sfr DR, int wL, int wR, sfr g)
{
    const sfr cL = sfl_sqrt(g*DL);
    const sfr cR = sfl_sqrt(g*DR);
    const sfr US = 0.5f*(uL+uR) + cL - cR;
    const sfr DS = 0.5f*(cL+cR) + 0.25f*(uL-uR);

    const int ld = (1-wL)*wR;
    const int rd = wL*(1-wR);
    const int bd = (1-wL)*(1-wR);

    sfl_speeds s;
    s.sl = sfl_min(uL - cL, US - DS);
    s.sr = sfl_max(uR + cR, US + DS);

    s.sl = ld!=0 ? uR - 2.0f*cR : s.sl;
    s.sr = ld!=0 ? uR + cR : s.sr;

    s.sl = rd!=0 ? uL - cL : s.sl;
    s.sr = rd!=0 ? uL + 2.0f*cL : s.sr;

    s.sl = bd!=0 ? 0.0f : s.sl;
    s.sr = bd!=0 ? 0.0f : s.sr;

    return s;
}

//  still water depth of a face from its two cells (reconstruct_WL); next to
//  a dry cell the depth of the wet one (wetdry_fluxes)
SFL_INL sfr sfl_df(sfr dl, sfr dr, int wL, int wR)
{
    const sfr m = 0.5f*(dr + dl);

    return (wL==1 && wR==0) ? dl : ((wL==0 && wR==1) ? dr : m);
}

//  ... of a face at a wall or an edge: m the one the host holds (set_walls: the face beyond the cell q towards qi), next to a dry
//  cell that of the wet one, as the face between the two (the ghost faces after sflow_eta::wetdry_fluxes)
SFL_INL sfr sfl_dfw(sfr m, const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *fl, int q, int qi)
{
    return int(fl[qi])==1 ? (int(wet[q])==1 ? (int(wet[qi])==1 ? m : dep[q]) : (int(wet[qi])==1 ? dep[qi] : m)) : m;
}

//  dry-stencil code of the cell q (sflow_reconstruct_weno::prepare); st:
//  the stride of the row.  Cells outside the grid and solids (fl 0) are
//  not dry.  3 and 4, one side dry: on a mild bed (mld, the bit mb: the bed between q and q+st not steeper than 1:1) and up
//  to a Froude number of 2 (U, V: the velocities; e, l, dep: the depth)
SFL_INL int sfl_slow(sfr g, const device sfr *e, const device sfr *l, const device sfr *dep, const device sfr *U,
                     const device sfr *V, int q)
{
    return U[q]*U[q] + V[q]*V[q] <= 4.0f*g*sfl_wl(e[q],l[q],dep[q]) ? 1 : 0;
}

SFL_INL int sfl_code(sfr g, const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfl_u8 *mld, int mb,
                     const device sfr *e, const device sfr *l, const device sfr *dep, const device sfr *U,
                     const device sfr *V, int q, int st)
{
    const int m2 = int(fl[q-2*st])*(1 - int(wet[q-2*st]));
    const int m1 = int(fl[q-st])*(1 - int(wet[q-st]));
    const int p1 = int(fl[q+st])*(1 - int(wet[q+st]));
    const int p2 = int(fl[q+2*st])*(1 - int(wet[q+2*st]));

    const int d3 = m1 | m2;
    const int d2 = m1 | p1;
    const int d1 = p1 | p2;

    if(int(wet[q])!=1 || (d1 | d3)==0)
    return 0;

    if((d1 & d3)!=0)
    return d2!=0 ? 1 : 2;

    if((d1 & d2)!=0 && (int(mld[q-st]) & int(mld[q-2*st]) & mb)!=0 && sfl_slow(g,e,l,dep,U,V,q)==1 && sfl_slow(g,e,l,dep,U,V,q-st)==1)
    return 3;

    if((d2 & d3)!=0 && (int(mld[q]) & int(mld[q+st]) & mb)!=0 && sfl_slow(g,e,l,dep,U,V,q)==1 && sfl_slow(g,e,l,dep,U,V,q+st)==1)
    return 4;

    return 0;
}

//  One face between the cells q and q+st of a row of nn cells; n: the place
//  of cell q in the row, -1 and nn-1 are the edges of the grid; a face
//  towards a solid inside the grid (fl 0) is a wall as well.  e, l: level (two
//  floats), un: normal velocity, mn: normal momentum, mt: tangential
//  momentum, dep: still water depth.  c: the WENO coefficients of the faces
//  of the row direction (cs entries per coefficient, face n at n+3)
//  the kind of the cell o of an edge: that of the side (k), or on a side with several of them (9) that of the cell, held
//  with its first number (ed, sfl_edge_x) as 4 kind + that number: 0 a wall, 1 an open edge of B 520, 2 the inflow and 3 the
//  outflow of B 60, 4 a patch outlet and 5 a patch inlet (B 440-442)
SFL_INL int sfl_kind(int k, const device sfr *ed, int o)
{
    return k==9 ? int(0.25f*ed[o]) : k;
}

//  the level between two cells, from which the pressure of their face is taken (sfl_face, sfl_bed): the mean of the two; at a
//  wall or an edge that of the cell of the fluid, beside a dry cell that of the wet one (whose level the face has: water at
//  rest at a shoreline keeps its balance to the last digit)
SFL_INL sfr sfl_face_z(const device sfr *e, const device sfl_u8 *fl, const device sfl_u8 *wet, int q, int qr)
{
    const int a = int(fl[q]), b = int(fl[qr]);
    const int wa = int(wet[q]), wb = int(wet[qr]);
    const int ta = (a!=0 && (b==0 || (wa==1 && wb!=1))) ? 1 : 0;
    const int tb = (b!=0 && (a==0 || (wb==1 && wa!=1))) ? 1 : 0;
    return 0.5f*((tb==0 ? e[q] : e[qr]) + (ta==0 ? e[qr] : e[q]));
}

SFL_INL void sfl_face(const sfl_par P, int q, int st, int n, int nn, int olo, int ohi, const device sfr *c, int cs,
                      const device sfr *e, const device sfr *l, const device sfr *un,
                      const device sfr *mn, const device sfr *mt,
                      const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *flg, const device sfr *dwf,
                      device sfr *FE, device sfr *FN, device sfr *FT, const device sfr *sp,
                      const device sfr *ot, const device sfr *met, int mo, const device sfr *lid, const device sfl_u8 *mld)
{
    const int q1 = q-2*st, q2 = q-st, q4 = q+st, q5 = q+2*st, q6 = q+3*st;
    const int o = n+3;
    const int wL = int(wet[q]), wR = int(wet[q4]);
    const int ww = wL*wR;

    //  face states (both cells wet); X 402 1: the surface of the pressure head zeta = eta - pbh (sps = -pbh), the
    //  level of the face from it with the pressure head of the face ps (sflow_momentum_func::reconstruct).  A face
    //  with a dry cell takes none of them (below): its WENO states are left out, on dry land and at the fronts
    //  (P.mode bit 2, REEF3D_SFLOW_DEVICE_DRYSKIP 0: computed and thrown away as before; the same numbers)
    const int xs = P.xps;
    const sfr ps = xs!=0 ? -0.5f*(sp[q] + sp[q4]) : 0.0f;
    sfr el = 0.0f, er = 0.0f, ul = 0.0f, ur = 0.0f, ml = 0.0f, mr = 0.0f, tl = 0.0f, tr = 0.0f;

    //  curvilinear grid (sflow_curv::normal, normal_velocities): the unit normal of the face (mo 0: an i-face, SX1 SY1
    //  LEN1; 3: a j-face, SX2 SY2 LEN2), cn its component along the face direction of the row, ct the other one; the
    //  velocity the faces carry is the normal one, U nx + V ny of the reconstructed U and V (ot: the velocity of the
    //  other direction)
    sfr nxf = mo==0 ? 1.0f : 0.0f, nyf = mo==0 ? 0.0f : 1.0f;
    if(P.curv!=0)
    {
        const sfr fsx = met[7*q+mo], fsy = met[7*q+mo+1], fln = met[7*q+mo+2];
        nxf = fln>0.0f ? fsx/fln : nxf;
        nyf = fln>0.0f ? fsy/fln : nyf;
    }

    if(ww==1 || (P.mode&4)!=0)
    {
        const int mb = mo==0 ? 1 : 2;
        const int cl = sfl_code(P.g,wet,flg,mld,mb,e,l,dep,un,ot,q,st);
        const int cr = sfl_code(P.g,wet,flg,mld,mb,e,l,dep,un,ot,q4,st);

        el = xs!=0 ? sfl_weno_l(e[q1]+sp[q1],e[q2]+sp[q2],e[q]+sp[q],e[q4]+sp[q4],e[q5]+sp[q5],c,o,cs,cl,P.psi) + ps
                   : sfl_weno_l(e[q1],e[q2],e[q],e[q4],e[q5],c,o,cs,cl,P.psi);
        er = xs!=0 ? sfl_weno_r(e[q2]+sp[q2],e[q]+sp[q],e[q4]+sp[q4],e[q5]+sp[q5],e[q6]+sp[q6],c,o+18*cs,cs,cr,P.psi) + ps
                   : sfl_weno_r(e[q2],e[q],e[q4],e[q5],e[q6],c,o+18*cs,cs,cr,P.psi);

        ul = sfl_weno_l(un[q1],un[q2],un[q],un[q4],un[q5],c,o,cs,cl,P.psi);
        ur = sfl_weno_r(un[q2],un[q],un[q4],un[q5],un[q6],c,o+18*cs,cs,cr,P.psi);

        ml = sfl_weno_l(mn[q1],mn[q2],mn[q],mn[q4],mn[q5],c,o,cs,cl,P.psi);
        mr = sfl_weno_r(mn[q2],mn[q],mn[q4],mn[q5],mn[q6],c,o+18*cs,cs,cr,P.psi);

        tl = sfl_weno_l(mt[q1],mt[q2],mt[q],mt[q4],mt[q5],c,o,cs,cl,P.psi);
        tr = sfl_weno_r(mt[q2],mt[q],mt[q4],mt[q5],mt[q6],c,o+18*cs,cs,cr,P.psi);

        if(P.curv!=0)
        {
            const sfr vl = sfl_weno_l(ot[q1],ot[q2],ot[q],ot[q4],ot[q5],c,o,cs,cl,P.psi);
            const sfr vr = sfl_weno_r(ot[q2],ot[q],ot[q4],ot[q5],ot[q6],c,o+18*cs,cs,cr,P.psi);

            ul = mo==0 ? ul*nxf + vl*nyf : vl*nxf + ul*nyf;
            ur = mo==0 ? ur*nxf + vr*nyf : vr*nxf + ur*nyf;
        }
    }
    const sfr cn = mo==0 ? nxf : nyf, ct = mo==0 ? nyf : nxf;

    const sfr df = sfl_df(dep[q],dep[q4],wL,wR);

    sfr Dl = sfl_max(el + df,P.a244);
    sfr Dr = sfl_max(er + df,P.a244);
    sfr dD = ((P.mode&1)!=0 && sfl_min(el + df,er + df)>P.a244) ? er - el : Dr - Dl;

    //  next to a dry cell: the level and the depth of the wet cell on both
    //  sides; two dry cells: their own; no velocity and no momentum
    //  (sflow_eta::wetdry_fluxes)
    const sfr eL = e[q] + l[q], eR = e[q4] + l[q4];
    const sfr hL = sfl_wl(e[q],l[q],dep[q]), hR = sfl_wl(e[q4],l[q4],dep[q4]);

    el = ww==1 ? el : (wL==1 ? eL : (wR==1 ? eR : eL));
    er = ww==1 ? er : (wL==1 ? eL : eR);
    Dl = ww==1 ? Dl : (wL==1 ? hL : (wR==1 ? hR : hL));
    Dr = ww==1 ? Dr : (wL==1 ? hL : hR);
    dD = ww==1 ? dD : Dr - Dl;
    ul = ww==1 ? ul : 0.0f;
    ur = ww==1 ? ur : 0.0f;
    ml = ww==1 ? ml : 0.0f;
    mr = ww==1 ? mr : 0.0f;
    tl = ww==1 ? tl : 0.0f;
    tr = ww==1 ? tr : 0.0f;

    //  X 402 2: below a rigid hull the long waves run with the depth plus the draft lid (sflow_signal_speed), and the jump
    //  of the depth in the mass flux is that of the level, not of the pressure head (sflow_HLL: lid_jump)
    const sfr lf = P.rig!=0 ? 0.5f*(lid[q] + lid[q4]) : 0.0f;
    const sfr hm = 0.5f*(Dl + Dr);
    dD = lf>0.0f ? dD*hm/sfl_max(hm + lf,1.0e-20f) : dD;

    const sfl_speeds s = sfl_signal(ul,ur,Dl+lf,Dr+lf,wL,wR,P.g);

    //  X 402 1: the pre-balanced form 0.5 g zeta^2 + g zeta (d + ps), zeta = eta - ps (ps 0 without it)
    //  zeta and the still water depth from the level z0 between the two cells, which the momentum of the cells adds again
    //  (sfl_face_z): with the zero of the levels 0.5 g zeta^2 and g zeta d cancel where the bed lies far above or below it, in
    //  single precision the remainder was noise (a sheet of 5 mm on a bed 1 m above the zero: 0.3 mm/s, growing with the square)
    const sfr z0 = sfl_face_z(e,flg,wet,q,q4);
    const sfr zl = (el - z0) - ps, zr = (er - z0) - ps;
    const sfr ds = (df + ps) + z0;

    sfr fe, fn, ft;

    if(P.curv==0)
    {
        fe = sfl_hll(s.sl,s.sr,ml,mr,dD);

        const sfr fl = ml*ul + 0.5f*P.g*zl*zl + P.g*zl*ds;
        const sfr fr = mr*ur + 0.5f*P.g*zr*zr + P.g*zr*ds;

        fn = sfl_hll(s.sl,s.sr,fl,fr,mr-ml);
        ft = sfl_hll(s.sl,s.sr,ul*tl,ur*tr,tr-tl);
    }
    else
    {
        //  sflow_curv::flux: the mass flux UH nx + VH ny, the momenta of both components carried by the normal
        //  velocity with the pressure along the normal
        const sfr pl = 0.5f*P.g*zl*zl + P.g*zl*ds;
        const sfr pr = 0.5f*P.g*zr*zr + P.g*zr*ds;

        fe = sfl_hll(s.sl,s.sr,ml*cn + tl*ct,mr*cn + tr*ct,dD);
        fn = sfl_hll(s.sl,s.sr,ml*ul + pl*cn,mr*ur + pr*cn,mr-ml);
        ft = sfl_hll(s.sl,s.sr,tl*ul + pl*ct,tr*ur + pr*ct,tr-tl);
    }

    //  no mass flux between a wet and a dry cell (sflow_HLL::aij_E)
    fe = wL!=wR ? 0.0f : fe;

    //  walls (sflow_HLL::flux_bc): no mass flux, no tangential momentum
    //  flux; the normal momentum flux from the cell at the wall, with the
    //  still water depth of the wall face as the CPU holds it (dwf: the
    //  ghost faces of dfx, sflow_device::set_walls)
    const int lo = int(flg[q])==0 ? 1 : 0;
    const int hi = int(flg[q4])==0 ? 1 : 0;
    const int qc = lo==1 ? q4 : q;
    const int qa = lo==1 ? q4 : q2;
    const sfr dw = (lo + hi)!=0 ? sfl_dfw(dwf[q],dep,wet,flg,qc,lo==1 ? q5 : q2) : 0.0f;
    const sfr ec = e[qc] + l[qc];
    const sfr hc = sfl_wl(e[qc],l[qc],dep[qc]);
    const sfr uc = un[qc];
    const sfr sw = sfl_abs(uc) + sfl_sqrt(P.g*hc);
    const sfr zc = (ec - z0) + (xs!=0 ? sp[qc] : 0.0f);
    const sfr dz = (dw + ps) + z0;
    const sfr fw = 0.5f*P.g*zc*zc + P.g*zc*dz + hc*uc*uc + (lo==1 ? -sw*hc*uc : sw*hc*uc);

    const int wall = lo + hi;

    //  open edges (sflow_HLL::flux_bc): the physical flux of the state of
    //  the ghost cell (the edge kernels hold it: level, velocities, momenta)
    const int qg = lo==1 ? q : q4;
    const sfr eg = e[qg] + l[qg];
    const sfr hg = sfl_wl(e[qg],l[qg],dep[qg]);
    const sfr ug = un[qg];
    const int op = (n<0 ? olo : 0) + (n==nn-1 ? ohi : 0);

    const sfr zg = (eg - z0) + (xs!=0 ? sp[qg] : 0.0f);
    sfr be, bn, bt;

    if(P.curv==0)
    {
        be = op!=0 ? hg*ug : 0.0f;
        bn = op!=0 ? hg*ug*ug + 0.5f*P.g*zg*zg + P.g*zg*dz : fw;
        bt = op!=0 ? mt[qg]*ug : 0.0f;
    }
    else
    {
        //  sflow_curv::flux_bc: a wall the normal momentum flux of the cell along the normal of the face (side -1: the
        //  wall on the -n side); an open edge the physical flux of the ghost state with its normal velocity
        const sfr ucn = mo==0 ? un[qc]*nxf + ot[qc]*nyf : ot[qc]*nxf + un[qc]*nyf;
        const sfr swc = sfl_abs(ucn) + sfl_sqrt(P.g*hc);
        const sfr pc = 0.5f*P.g*zc*zc + P.g*zc*dz;
        const sfr side = lo==1 ? -1.0f : 1.0f;
        const sfr fnrm = pc + hc*ucn*ucn + side*swc*hc*ucn;

        const sfr ugo = un[qg], ugt = ot[qg];
        const sfr ugn = mo==0 ? ugo*nxf + ugt*nyf : ugt*nxf + ugo*nyf;
        const sfr pg = 0.5f*P.g*zg*zg + P.g*zg*dz;

        be = op!=0 ? hg*ugn : 0.0f;
        bn = op!=0 ? hg*ugo*ugn + pg*cn : fnrm*cn;
        bt = op!=0 ? hg*ugt*ugn + pg*ct : fnrm*ct;
    }

    //  free outfall (sflow_HLL::boundary: brink_flux): the level of the outflow at or below the bed of the cell, the ghost
    //  cell dry.  Subcritical: critical flow for the specific energy of the cell; supercritical: the state of the cell
    if(P.bri!=0 && op==3 && hg<=P.a244)
    {
        const sfr os = lo==1 ? -1.0f : 1.0f;
        const sfr ue = sfl_max(os*uc,0.0f);
        const int sup = ue*ue>P.g*hc ? 1 : 0;
        //  (a cell with just the film gives no water)
        const int pf = hc>P.hof ? 1 : 0;
        const sfr hb = pf==1 ? (sup==1 ? hc : 2.0f*(hc + 0.5f*ue*ue/P.g)/3.0f) : 0.0f;
        const sfr ub = pf==1 ? (sup==1 ? ue : sfl_sqrt(P.g*hb)) : 0.0f;
        const sfr zb = hb>0.0f ? (hb - dw) - z0 : zg;

        be = os*hb*ub;
        bn = hb*ub*ub + 0.5f*P.g*zb*zb + P.g*zb*dz;
        bt = os*hb*ub*ot[qc];
    }

    FE[q] = wall!=0 ? be : fe;
    FN[q] = wall!=0 ? bn : fn;
    FT[q] = wall!=0 ? bt : ft;
}

//  the pressure and the bed slope of a cell at one of its faces: a the level of the cell above that of the face (z0), h the
//  depth of the face at the level of the cell.  Without -0.5 zeta^2 of the cell, the same on all its faces
SFL_INL sfr sfl_bed(sfr a, sfr h)
{
    return a*h - 0.5f*a*a;
}

SFL_INL void sfl_xface(const sfl_par P, int j, int gi,
                       const device sfr *eta, const device sfr *el, const device sfr *U,
                       const device sfr *UH, const device sfr *VH,
                       const device sfr *dep, const device sfl_u8 *wet, const device sfr *cx,
                       device sfr *FE, device sfr *FU, device sfr *FV, const device sfl_u8 *fl, const device sfr *dwx,
                       const device sfr *sp, const device sfr *V, const device sfr *met, const device sfr *lid, const device sfr *ed,
                       const device sfl_u8 *mld)
{
    const int i = gi - 1;
    const int klo = i<0 ? sfl_kind(P.oxm,ed,j) : 0, khi = i==P.nx-1 ? sfl_kind(P.oxp,ed,5*P.ny+j) : 0;

    sfl_face(P,sfl_q(i,j,P.nj),P.nj,i,P.nx,klo,khi,cx,P.nx+6,eta,el,U,UH,VH,dep,wet,fl,dwx,FE,FU,FV,sp,V,met,0,lid,mld);
}

SFL_INL void sfl_yface(const sfl_par P, int gj, int i,
                       const device sfr *eta, const device sfr *el, const device sfr *V,
                       const device sfr *UH, const device sfr *VH,
                       const device sfr *dep, const device sfl_u8 *wet, const device sfr *cy,
                       device sfr *FE, device sfr *FU, device sfr *FV, const device sfl_u8 *fl, const device sfr *dwy,
                       const device sfr *sp, const device sfr *U, const device sfr *met, const device sfr *lid, const device sfr *ed,
                       const device sfl_u8 *mld)
{
    const int j = gj - 1;
    const int klo = j<0 ? sfl_kind(P.oym,ed,i) : 0, khi = j==P.ny-1 ? sfl_kind(P.oyp,ed,5*P.nx+i) : 0;

    sfl_face(P,sfl_q(i,j,P.nj),1,j,P.ny,klo,khi,cy,P.nj,eta,el,V,VH,UH,dep,wet,fl,dwy,FE,FV,FU,sp,U,met,3,lid,mld);
}

//  sflow_eta::positivity_limit: the outflow of a cell is at most its water
//  above the film at the start of the stage.  The halo of KL is 1
SFL_INL void sfl_limit(const sfl_par P, int j, int i,
                       const device sfr *eta, const device sfr *el, const device sfr *dep,
                       const device sfr *FEx, const device sfr *FEy,
                       const device sfr *rdx, const device sfr *rdy, device sfr *KL, const device sfr *met,
                       const device sfr *hsr)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr fe = FEx[q], fw = FEx[q-P.nj], fn = FEy[q], fs = FEy[q-1];

    //  curvilinear grid: the outflow through the faces with their lengths over the area of the cell
    const sfr o = P.curv==0 ? (sfl_max(fe,0.0f) + sfl_max(-fw,0.0f))*rdx[i+3]
                            + (sfl_max(fn,0.0f) + sfl_max(-fs,0.0f))*rdy[j+3]
                            : (sfl_max(fe,0.0f)*met[7*q+2] + sfl_max(-fw,0.0f)*met[7*(q-P.nj)+2]
                            +  sfl_max(fn,0.0f)*met[7*q+5] + sfl_max(-fs,0.0f)*met[7*(q-1)+5])/met[7*q+6];

    //  (REEF3D::HYDRO: its rain and sources as well)
    const sfr avail = sfl_max(sfl_wl(eta[q],el[q],dep[q]) - P.wdc,0.0f) + (P.hyd!=0 ? P.dt*sfl_hsrc(P,hsr,q) : 0.0f);

    KL[q] = (P.dt*o>avail && o>0.0f) ? avail/(P.dt*o) : 1.0f;
}

//  sflow_eta::update: continuity with the limited mass fluxes (a face takes
//  the factor of its donor cell), eta of the stage output as an increment on
//  the stage state, summed in two floats.  0: the start of the step, s: the
//  stage state; the output may be the arrays of 0 (the last stage)
SFL_INL void sfl_eta(const sfl_par P, int j, int i,
                     const device sfr *eta0, const device sfr *el0,
                     const device sfr *etas, const device sfr *els,
                     device sfr *etao, device sfr *elo,
                     const device sfl_u8 *wet,
                     const device sfr *FEx, const device sfr *FEy, const device sfr *KL,
                     const device sfr *rdx, const device sfr *rdy, const device sfr *met,
                     const device sfr *wvf, const device sfr *hsr)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    //  the faces of the edges of the grid are not limited (in- and outflow of open edges)
    const sfr fe = FEx[q]*(i+1<P.nx ? (FEx[q]>0.0f ? KL[q] : KL[q+nj]) : 1.0f);
    const sfr fw = FEx[q-nj]*(i>0 ? (FEx[q-nj]>0.0f ? KL[q-nj] : KL[q]) : 1.0f);
    const sfr fn = FEy[q]*(j+1<P.ny ? (FEy[q]>0.0f ? KL[q] : KL[q+1]) : 1.0f);
    const sfr fs = FEy[q-1]*(j>0 ? (FEy[q-1]>0.0f ? KL[q-1] : KL[q]) : 1.0f);

    //  curvilinear grid: the fluxes times the lengths of the faces over the area of the cell (sflow_eta::update)
    sfr K = P.curv==0 ? -(fe - fw)*rdx[i+3] - (fn - fs)*rdy[j+3]
                      : -(fe*met[7*q+2] - fw*met[7*(q-nj)+2] + fn*met[7*q+5] - fs*met[7*(q-1)+5])/met[7*q+6];
    //  REEF3D::SEASTATE, vortex force (A 751 2): the Stokes transport (seastate_sflow::mass_source)
    K = (P.wvf & 2)!=0 ? K - P.wvr*wvf[7*q+2] : K;
    K = int(wet[q])==1 ? K : 0.0f;
    //  REEF3D::HYDRO: rain and sources, on wet and dry cells (hydro_sflow::mass_source)
    K = P.hyd!=0 ? K + sfl_hsrc(P,hsr,q) : K;

    const sfr es = etas[q];
    const sfr ls = els[q];
    const sfr y = (P.a*((eta0[q] - es) + (el0[q] - ls)) + (1.0f - P.a)*P.dt*K) + ls;
    const sfr eo = es + y;
    const sfr bp = eo - es;
    const sfr ap = eo - bp;
    const sfr lo = (es - ap) + (y - bp);

    etao[q] = eo;
    elo[q] = (P.mode&2)!=0 ? lo : 0.0f;
}

//  sflow_eta::wetdry, first sweep: T = 1 for a cell that is wet after the
//  stage.  A 243 2: a dry cell gets wet from a higher wet neighbour with
//  water above the film, a wet cell dries at the film.  A 243 1: by the
//  depth alone.  Nothing is changed here: every cell reads the levels of
//  the stage output as they are
SFL_INL void sfl_wetdry_a(const sfl_par P, int j, int i,
                          const device sfr *eta, const device sfr *el, const device sfr *dep,
                          const device sfl_u8 *wet, device sfl_u8 *T, const device sfl_u8 *fl, const device sfl_u8 *ew)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr lim = P.wdc + P.eps;
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    //  a neighbour of the fluid (fl: not outside the grid, not a solid), wet, higher, with water above the film
    const int qe = int(fl[q+nj])==1 ? q+nj : q;
    const int qw = int(fl[q-nj])==1 ? q-nj : q;
    const int qn = int(fl[q+1])==1 ? q+1 : q;
    const int qs = int(fl[q-1])==1 ? q-1 : q;

    const int ge = (int(wet[qe])==1 && ((eta[qe] - eta[q]) + (el[qe] - el[q]))>0.0f && sfl_wl(eta[qe],el[qe],dep[qe])>lim) ? 1 : 0;
    const int gw = (int(wet[qw])==1 && ((eta[qw] - eta[q]) + (el[qw] - el[q]))>0.0f && sfl_wl(eta[qw],el[qw],dep[qw])>lim) ? 1 : 0;
    const int gn = (int(wet[qn])==1 && ((eta[qn] - eta[q]) + (el[qn] - el[q]))>0.0f && sfl_wl(eta[qn],el[qn],dep[qn])>lim) ? 1 : 0;
    const int gs = (int(wet[qs])==1 && ((eta[qs] - eta[q]) + (el[qs] - el[q]))>0.0f && sfl_wl(eta[qs],el[qs],dep[qs])>lim) ? 1 : 0;

    const int t2 = int(wet[q])==0 ? (ge | gw | gn | gs) : (h<=lim ? 0 : 1);
    const int t1 = h<lim ? 0 : 1;

    //  a level at the edge above the bed of the cell: the water comes from outside.  Semi-implicit step: wet by its own
    //  depth; explicit step: from the higher level beyond the edge, as from a wet neighbour (sflow_eta::wetdry, edgewet)
    const int te = (P.ewt!=0 && P.a243>0 && int(ew[q])==1 && (P.ewt==1 || h>=lim)) ? 1 : 0;

    //  REEF3D::HYDRO: a cell gets wet by its own depth as well (hydro_sflow::wetting)
    const int th = (P.sht!=0 && P.a243>0 && h>=lim) ? 1 : 0;

    T[q] = sfl_u8(int(fl[q])==0 ? 0 : ((te | th)==1 ? 1 : (P.a243==2 ? t2 : (P.a243==1 ? t1 : 1))));
}

//  second sweep: a wet cell without a wet neighbour in x and in y is dry
//  (a wall counts as no neighbour); a cell that dried takes the film: the
//  level wdc above its bed, exact in two floats
SFL_INL void sfl_wetdry_b(const sfl_par P, int j, int i,
                          device sfr *eta, device sfr *el, const device sfr *dep,
                          const device sfl_u8 *wet, const device sfl_u8 *T, device sfl_u8 *wetn, const device sfl_u8 *fl,
                          const device sfl_u8 *ew)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr lim = P.wdc + P.eps;
    const sfr d = dep[q];
    const sfr h = sfl_wl(eta[q],el[q],d);

    //  a wall: the edge of the grid or a solid
    const int oe = int(fl[q+nj])==1 ? 0 : 1;
    const int ow = int(fl[q-nj])==1 ? 0 : 1;
    const int on = int(fl[q+1])==1 ? 0 : 1;
    const int os = int(fl[q-1])==1 ? 0 : 1;

    //  dry neighbours; beyond a wall the flag of the cell itself, wet
    const int de = oe==1 ? 0 : 1 - int(T[q+nj]);
    const int dw = ow==1 ? 0 : 1 - int(T[q-nj]);
    const int dn = on==1 ? 0 : 1 - int(T[q+1]);
    const int ds = os==1 ? 0 : 1 - int(T[q-1]);

    const int isox = (dw & oe) | (de & ow) | (dw & de);
    const int isoy = (ds & on) | (dn & os) | (ds & dn);

    const int t = int(T[q]);

    //  (not at an edge that floods the cell, and not with the sheets of REEF3D::HYDRO: a puddle)
    const int te = (P.ewt!=0 && int(ew[q])==1) ? 1 : 0;

    wetn[q] = sfl_u8((int(fl[q])==0 || (P.a243>0 && P.sht==0 && te==0 && (isox & isoy)!=0)) ? 0 : t);

    //  the film
    const int dried = P.a243==2 ? ((int(wet[q])==1 && h<=lim) ? 1 : 0)
                    : (P.a243==1 ? (h<lim ? 1 : 0) : (h<P.wdc ? 1 : 0));

    const sfr a = P.wdc;
    const sfr b = -d;
    const sfr s = a + b;
    const sfr bb = s - a;
    const sfr e = (a - (s - bb)) + (b - bb);

    //  A 243 2: a cell dries with the water it holds, the film only below it (sflow_eta::wetdry)
    const int film = (dried==1 && (P.a243!=2 || h<P.wdc) && P.nofilm==0 && int(fl[q])==1) ? 1 : 0;

    eta[q] = film==1 ? s : eta[q];
    el[q] = film==1 ? ((P.mode&2)!=0 ? e : 0.0f) : el[q];
}

//  The momentum of the stage output: flux divergence and bed slope term with
//  the wet flags of the stage (wet), Manning friction implicit in the Euler
//  step of the stage (sflow_rough_manning::factor), the Froude limiter and
//  the velocities with the flags after wetdry (wetn) and the depth of the
//  stage output (velcalc).  ks2: g n^2 of the cell and
//  (1.16 u_rms)^2 of the waves at the bed (REEF3D::SEASTATE, P.wvr the ramp), fc: its Coriolis parameter
//  the Froude limiter of the momenta of a wet cell (velcalc): A 531 h sqrt(g h); with in- and outflow (B 60) 0.1 of it
//  in thin water (below A 232) next to a dry cell (beyond the edge of the grid the flag of the cell itself, the ghost
//  cells of the wet flags of zero gradient)
SFL_INL sfr sfl_froude_lim(const sfl_par P, int q, int i, int j, sfr h, const device sfl_u8 *wet,
                           const device sfl_u8 *fl)
{
    const int nj = P.nj;
    const sfr l = P.a531*h*sfl_sqrt(P.g*h);

    //  (the sheets of REEF3D::HYDRO: at every depth)
    if(P.io==0 || !(h<P.a232 || P.sht!=0))
    return l;

    //  a solid and the edge of the grid: the flag of the cell (the ghost cells of the wet flags of zero gradient,
    //  gcsl_start4Vint)
    const int we = (i+1<P.nx && int(fl[q+nj])!=0) ? int(wet[q+nj]) : int(wet[q]);
    const int ww = (i>0 && int(fl[q-nj])!=0) ? int(wet[q-nj]) : int(wet[q]);
    const int wn = (j+1<P.ny && int(fl[q+1])!=0) ? int(wet[q+1]) : int(wet[q]);
    const int ws = (j>0 && int(fl[q-1])!=0) ? int(wet[q-1]) : int(wet[q]);
    const int de = 1 - we, dw = 1 - ww, dn = 1 - wn, ds = 1 - ws;

    //  0.1 as the CPU has it in double, 0.1f in single precision
    const sfr tenth = sfr(1.0f)/sfr(10.0f);

    //  (curvilinear grid: the limit times 0.1, velcalc)
    return (de | dw | dn | ds)!=0 ? (P.curv!=0 ? l*tenth : tenth*P.a531*h*sfl_sqrt(P.g*h)) : l;
}

SFL_INL void sfl_mom(const sfl_par P, int j, int i,
                     const device sfr *etas, const device sfr *els,
                     const device sfr *etao, const device sfr *elo,
                     device sfr *uh0, const device sfr *uhs, device sfr *uho,
                     device sfr *vh0, const device sfr *vhs, device sfr *vho,
                     device sfr *U, device sfr *V,
                     const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *wetn,
                     const device sfr *FUx, const device sfr *FVx,
                     const device sfr *FUy, const device sfr *FVy,
                     const device sfr *rdx, const device sfr *rdy, const device sfr *ks2,
                     const device sfr *fc, const device sfl_u8 *fl, const device sfr *dwx, const device sfr *dwy,
                     const device sfr *fdx, const device sfr *fdy, const device sfr *sp, const device sfr *met)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wet[q]);
    const int wn = int(wetn[q]);
    const sfr rx = rdx[i+3];
    const sfr ry = rdy[j+3];
    const sfr d = dep[q];
    const sfr es = etas[q] + els[q];

    //  still water depth of the four faces; a wall face (the edge of the
    //  grid, a solid) the one the CPU holds (dwx, dwy: the ghost faces of
    //  dfx, dfy, sflow_device::set_walls)
    const int qe = int(fl[q+nj])==1 ? q : q-nj;
    const int qw = int(fl[q-nj])==1 ? q-nj : q;
    const int qn = int(fl[q+1])==1 ? q : q-1;
    const int qs = int(fl[q-1])==1 ? q-1 : q;

    const sfr dfe = qe==q ? sfl_df(dep[qe],dep[qe+nj],int(wet[qe]),int(wet[qe+nj])) : sfl_dfw(dwx[q],dep,wet,fl,q,q-nj);
    const sfr dfw = qw==q-nj ? sfl_df(dep[qw],dep[qw+nj],int(wet[qw]),int(wet[qw+nj])) : sfl_dfw(dwx[q-nj],dep,wet,fl,q,q+nj);
    const sfr dfn = qn==q ? sfl_df(dep[qn],dep[qn+1],int(wet[qn]),int(wet[qn+1])) : sfl_dfw(dwy[q],dep,wet,fl,q,q-1);
    const sfr dfs = qs==q-1 ? sfl_df(dep[qs],dep[qs+1],int(wet[qs]),int(wet[qs+1])) : sfl_dfw(dwy[q-1],dep,wet,fl,q,q+1);

    //  X 402 1: g zeta d(d + ps)/dx, zeta = eta - pbh, ps the pressure head of the faces (sflow_pressure::bedslope_x)
    const int xs = P.xps;
    const sfr ze = xs!=0 ? es + sp[q] : es;
    const sfr pe = xs!=0 ? -0.5f*(sp[q] + sp[q+nj]) : 0.0f, pw = xs!=0 ? -0.5f*(sp[q-nj] + sp[q]) : 0.0f;
    const sfr pn = xs!=0 ? -0.5f*(sp[q] + sp[q+1]) : 0.0f, pz = xs!=0 ? -0.5f*(sp[q-1] + sp[q]) : 0.0f;

    //  (from the levels between the cells, sfl_face: z0)
    const sfr zo = xs!=0 ? sp[q] : 0.0f;
    const sfr be = sfl_bed((es - sfl_face_z(etas,fl,wet,q,q+nj)) + zo,(dfe + pe) + ze);
    const sfr bw = sfl_bed((es - sfl_face_z(etas,fl,wet,q-nj,q)) + zo,(dfw + pw) + ze);
    const sfr bn = sfl_bed((es - sfl_face_z(etas,fl,wet,q,q+1)) + zo,(dfn + pn) + ze);
    const sfr bs = sfl_bed((es - sfl_face_z(etas,fl,wet,q-1,q)) + zo,(dfs + pz) + ze);

    sfr F = -(FUx[q] - FUx[q-nj])*rx - (FUy[q] - FUy[q-1])*ry + P.g*(be - bw)*rx;
    sfr G = -(FVx[q] - FVx[q-nj])*rx - (FVy[q] - FVy[q-1])*ry + P.g*(bn - bs)*ry;

    //  curvilinear grid: the divergence with the lengths of the faces over the area (sflow_curv::divergence), the bed
    //  slope with the face vectors (sflow_curv::pgrad)
    if(P.curv!=0)
    {
        const int m = 7*q, mw = 7*(q-nj), ms = 7*(q-1);
        const sfr ar = met[m+6];

        F = -((FUx[q]*met[m+2] - FUx[q-nj]*met[mw+2] + FUy[q]*met[m+5] - FUy[q-1]*met[ms+5])/ar)
          + P.g*(be*met[m] - bw*met[mw] + bn*met[m+3] - bs*met[ms+3])/ar;
        G = -((FVx[q]*met[m+2] - FVx[q-nj]*met[mw+2] + FVy[q]*met[m+5] - FVy[q-1]*met[ms+5])/ar)
          + P.g*(be*met[m+1] - bw*met[mw+1] + bn*met[m+4] - bs*met[ms+4])/ar;
    }

    //  the dispersion term of A 220 3 (sflow_pjm_quad::upgrad; the explicit step with the non-hydrostatic pressure)
    //  and the implicit diffusion of A 212 2 (its increments of the momenta per time)
    F += (P.nh!=0 || P.xfd!=0) ? fdx[q] : 0.0f;
    G += (P.nh!=0 || P.xfd!=0) ? fdy[q] : 0.0f;

    //  wind stress and air pressure gradient (W 200, met_forcing::source_sflow): Tx - WL Gx with the depth of the
    //  stage state; the Coriolis force: f VH, -f UH of the stage state
    //  (bit 3: the shear stress between a hull and the water below it, hull_fric)
    if((P.mw & 13)!=0)
    {
        F += fc[5*q+1];
        G += fc[5*q+2];
    }
    if((P.mw & 2)!=0)
    {
        const sfr hw = sfl_wl(etas[q],els[q],d);
        F -= hw*fc[5*q+3];
        G -= hw*fc[5*q+4];
    }
    F += P.cor!=0 ? fc[5*q]*vhs[q] : 0.0f;
    G -= P.cor!=0 ? fc[5*q]*uhs[q] : 0.0f;

    F = w==1 ? F : 0.0f;
    G = w==1 ? G : 0.0f;

    //  friction factor 1/(1 + dt gamma) from the stage state
    const sfr hs = sfl_wl(etas[q],els[q],d);
    const sfr hf = hs>P.a244 ? hs : 1.0e20f;
    const sfr u = U[q], v = V[q];
    //  (vegetation, A 239 1: bed and plants as one resistance)
    const sfr cb = ks2[2*q]/sfl_cbrt(hf);
    const sfr cf = P.vg>0 ? sfl_veg_cell(P,ks2,q,cb,hf) : cb;
    const sfr uw2 = P.wvr*P.wvr*ks2[2*q+1];
    const sfr fr = (P.fric!=0 && wn==1) ? 1.0f/(1.0f + P.dt*cf*sfl_sqrt(u*u + v*v + uw2)/hf) : 1.0f;

    const sfr us = uhs[q];
    const sfr vs = vhs[q];
    const sfr b = 1.0f - P.a;

    const sfr u0 = uh0[q];
    const sfr v0 = vh0[q];

    sfr uo = us + (P.a*(u0 - us) + b*(fr*(us + P.dt*F) - us));
    sfr vo = vs + (P.a*(v0 - vs) + b*(fr*(vs + P.dt*G) - vs));

    const sfr h = sfl_wl(etao[q],elo[q],d);
    const sfr lim = sfl_froude_lim(P,q,i,j,h,wetn,fl);

    if(P.curv==0)
    {
        uo = sfl_max(sfl_min(uo,lim),-lim);
        vo = sfl_max(sfl_min(vo,lim),-lim);
    }
    else
    //  curvilinear grid: on the magnitude of the discharge (velcalc), as often as the CPU stage calls velcalc (mode 1
    //  in the stage, 0 and 2 in stage_finish): the scaling is not exact, a second one can change the last digit
    for(int r=0; r<3; ++r)
    {
        sfr fac = sfl_sqrt(uo*uo + vo*vo);

        if(wn==1 && fac>lim)
        {
            fac = lim/fac;
            uo *= fac;
            vo *= fac;
        }
    }

    uo = wn==1 ? uo : 0.0f;
    vo = wn==1 ? vo : 0.0f;

    const sfr hv = h>P.a244 ? h : 1.0e20f;

    //  a cell that is dry after the stage loses the momentum of the start
    //  of the step as well (sflow_eta::wetdry clears UH, VH of the step)
    uh0[q] = wn==1 ? u0 : 0.0f;
    vh0[q] = wn==1 ? v0 : 0.0f;

    uho[q] = uo;
    vho[q] = vo;
    U[q] = uo/hv;
    V[q] = vo/hv;
}

//  The ghost cells of the west and east edge (vel_bc, ghostcells,
//  iowave::sflow_open_edges).
//
//  A wall: the level of the cell at the wall (zero gradient), the velocities
//  mirrored (free slip: the normal one reversed), the momenta velocity times
//  the depth of the cell at the wall.
//
//  An open edge (B 520 methods 3-6): the host sets the state of the ghost
//  cells once per step from the cell at the edge and the background (tide),
//  five numbers per cell of the edge in ed, the edge at x- first:
//  ed[(5*side + k)*ny + j], k = 0: 1 if the level is held over the step
//  (Riemann, clamped level), 2 if in the stages the cell is wet
//  (outflow side of B 60 with F 50 2/3), 1 and 2 that level in two numbers, 3 and 4 the
//  velocities u, v.  Otherwise the level of the cell at the edge (Flather,
//  clamped discharge).  The momenta are velocity times the depth of the ghost
//  cell.
//
//  P.pass 1: the level of the open edges only (after sfl_eta: wetdry reads
//  it, and a cell at the edge that dries does not change it); 2: everything
//  else
SFL_INL void sfl_edge_x(const sfl_par P, int j, int s,
                        device sfr *eta, device sfr *el, device sfr *uh, device sfr *vh, device sfr *U, device sfr *V,
                        const device sfr *dep, const device sfr *ed, const device sfr *met, const device sfl_u8 *wet,
                        const device sfr *eta0, const device sfr *el0)
{
    const int ny = P.ny;

    for(int side=0; side<2; ++side)
    {
        const int sk = side==0 ? P.oxm : P.oxp;
        const int bc = side==0 ? sfl_q(0,j,P.nj) : sfl_q(P.nx-1,j,P.nj);
        const int g = side==0 ? sfl_q(-1-s,j,P.nj) : sfl_q(P.nx+s,j,P.nj);
        const int c = side==0 ? sfl_q(s,j,P.nj) : sfl_q(P.nx-1-s,j,P.nj);
        const int o = 5*side*ny + j;
        const int open = sfl_kind(sk,ed,o);
        const sfr ow = sk==9 ? ed[o] - sfr(4*open) : ed[o];

        //  a free outfall (P.bri): the ghost cells beside a dry cell keep their level (at their bed since the cell was wet, before
        //  that of the start; eta0, el0: the state before), for the stage the cell gets wet in
        const int hold = (P.bri!=0 && open==3 && ow>1.5f && int(wet[bc])!=1 && (ed[o+ny] + dep[bc]) + ed[o+2*ny]<=P.a244) ? 1 : 0;
        const int own = (open!=0 && ow>0.5f && (ow<1.5f || int(wet[bc])==1)) ? 1 : 0;

        //  the level
        if(P.pass!=2 && (open!=0 || P.pass==0))
        {
            eta[g] = own==1 ? ed[o+ny] : (hold==1 ? eta0[g] : eta[bc]);
            el[g] = own==1 ? ed[o+2*ny] : (hold==1 ? el0[g] : el[bc]);
        }

        if(P.pass!=1)
        {
            if(open==0)
            {
                eta[g] = eta[bc];
                el[g] = el[bc];
            }

            const sfr h = sfl_wl(eta[g],el[g],dep[g]);
            //  a wall mirrors, an inflow side of B 98 2 continues the edge cell (P.gsw 16 x-, 32 x+); the outflow side
            //  of B 60 (open 3) continues it without a velocity into the grid (outflow_clip), a patch outlet (4) as it is
            const int neu = (P.gsw & (side==0 ? 16 : 32))!=0 ? 1 : 0;
            const sfr uo = side==0 ? sfl_min(U[bc],0.0f) : sfl_max(U[bc],0.0f);
            //  a cell at the film beside a patch with a water level (sflow_momentum_func::film_edge)
            const int film = (P.ewt==1 && open==4 && own==1 && sfl_wl(eta[bc],el[bc],dep[bc])<=P.a244) ? 1 : 0;
            const sfr up = film==1 ? uh[bc]/P.a244 : U[bc], vp = film==1 ? vh[bc]/P.a244 : V[bc];
            sfr ug = open==3 ? uo : (open==4 ? up : open!=0 ? ed[o+3*ny] : (neu==1 ? U[bc] : -U[c]));
            sfr vg = open==3 ? V[bc] : (open==4 ? vp : open!=0 ? ed[o+4*ny] : (neu==1 ? V[bc] : V[c]));

            //  curvilinear grid: a wall mirrors along the normal of its face (sflow_curv::wall_mirror), the outflow
            //  side clips the inflow along the outward normal (outflow_clip)
            if(P.curv!=0 && (open==0 || open==3))
            {
                const int m = side==0 ? 7*sfl_q(-1,j,P.nj) : 7*bc;
                const sfr fln = met[m+2];
                const sfr nxv = fln>0.0f ? met[m]/fln : 1.0f, nyv = fln>0.0f ? met[m+1]/fln : 0.0f;

                if(open==0)
                {
                    const sfr unc = U[c]*nxv + V[c]*nyv;
                    ug = U[c] - 2.0f*unc*nxv;
                    vg = V[c] - 2.0f*unc*nyv;
                }
                else
                {
                    const sfr ox = side==0 ? -nxv : nxv, oy = side==0 ? -nyv : nyv;
                    const sfr uno = U[bc]*ox + V[bc]*oy;
                    ug = uno<0.0f ? U[bc] - uno*ox : U[bc];
                    vg = uno<0.0f ? V[bc] - uno*oy : V[bc];
                }
            }

            U[g] = ug;
            V[g] = vg;
            uh[g] = ug*h;
            vh[g] = vg*h;
        }
    }
}

//  south and north edge: ed[(5*side + k)*nx + i], the edge at y- first
SFL_INL void sfl_edge_y(const sfl_par P, int s, int i,
                        device sfr *eta, device sfr *el, device sfr *uh, device sfr *vh, device sfr *U, device sfr *V,
                        const device sfr *dep, const device sfr *ed, const device sfr *met, const device sfl_u8 *wet,
                        const device sfr *eta0, const device sfr *el0)
{
    const int nx = P.nx;

    for(int side=0; side<2; ++side)
    {
        const int sk = side==0 ? P.oym : P.oyp;
        const int bc = side==0 ? sfl_q(i,0,P.nj) : sfl_q(i,P.ny-1,P.nj);
        const int g = side==0 ? sfl_q(i,-1-s,P.nj) : sfl_q(i,P.ny+s,P.nj);
        const int c = side==0 ? sfl_q(i,s,P.nj) : sfl_q(i,P.ny-1-s,P.nj);
        const int o = 5*side*nx + i;
        const int open = sfl_kind(sk,ed,o);
        const sfr ow = sk==9 ? ed[o] - sfr(4*open) : ed[o];

        const int hold = (P.bri!=0 && open==3 && ow>1.5f && int(wet[bc])!=1 && (ed[o+nx] + dep[bc]) + ed[o+2*nx]<=P.a244) ? 1 : 0;
        const int own = (open!=0 && ow>0.5f && (ow<1.5f || int(wet[bc])==1)) ? 1 : 0;

        if(P.pass!=2 && (open!=0 || P.pass==0))
        {
            eta[g] = own==1 ? ed[o+nx] : (hold==1 ? eta0[g] : eta[bc]);
            el[g] = own==1 ? ed[o+2*nx] : (hold==1 ? el0[g] : el[bc]);
        }

        if(P.pass!=1)
        {
            if(open==0)
            {
                eta[g] = eta[bc];
                el[g] = el[bc];
            }

            const sfr h = sfl_wl(eta[g],el[g],dep[g]);
            const int neu = (P.gsw & (side==0 ? 64 : 128))!=0 ? 1 : 0;
            const sfr vo = side==0 ? sfl_min(V[bc],0.0f) : sfl_max(V[bc],0.0f);
            const int film = (P.ewt==1 && open==4 && own==1 && sfl_wl(eta[bc],el[bc],dep[bc])<=P.a244) ? 1 : 0;
            const sfr up = film==1 ? uh[bc]/P.a244 : U[bc], vp = film==1 ? vh[bc]/P.a244 : V[bc];
            sfr ug = open==3 ? U[bc] : (open==4 ? up : open!=0 ? ed[o+3*nx] : (neu==1 ? U[bc] : U[c]));
            sfr vg = open==3 ? vo : (open==4 ? vp : open!=0 ? ed[o+4*nx] : (neu==1 ? V[bc] : -V[c]));

            //  curvilinear grid: as sfl_edge_x with the j-faces
            if(P.curv!=0 && (open==0 || open==3))
            {
                const int m = side==0 ? 7*sfl_q(i,-1,P.nj) : 7*bc;
                const sfr fln = met[m+5];
                const sfr nxv = fln>0.0f ? met[m+3]/fln : 0.0f, nyv = fln>0.0f ? met[m+4]/fln : 1.0f;

                if(open==0)
                {
                    const sfr unc = U[c]*nxv + V[c]*nyv;
                    ug = U[c] - 2.0f*unc*nxv;
                    vg = V[c] - 2.0f*unc*nyv;
                }
                else
                {
                    const sfr ox = side==0 ? -nxv : nxv, oy = side==0 ? -nyv : nyv;
                    const sfr uno = U[bc]*ox + V[bc]*oy;
                    ug = uno<0.0f ? U[bc] - uno*ox : U[bc];
                    vg = uno<0.0f ? V[bc] - uno*oy : V[bc];
                }
            }

            U[g] = ug;
            V[g] = vg;
            uh[g] = ug*h;
            vh[g] = vg*h;
        }
    }
}

//  dry cells carry no momentum (the end of sflow_eta::wetdry, for the sweep
//  at the end of the step)
SFL_INL void sfl_dry(const sfl_par P, int j, int i,
                     device sfr *uh, device sfr *vh, device sfr *U, device sfr *V, const device sfl_u8 *wet,
                     device sfr *us, device sfr *vs)
{
    const int q = sfl_q(i,j,P.nj);
    const int w = int(wet[q]);

    //  the velocities before it, for the face velocities of the outputs (sflow_device::faces_before); P.pass 1
    if(P.pass==1)
    {
        us[q] = U[q];
        vs[q] = V[q];
    }

    uh[q] = w==1 ? uh[q] : 0.0f;
    vh[q] = w==1 ? vh[q] : 0.0f;
    U[q] = w==1 ? U[q] : 0.0f;
    V[q] = w==1 ? V[q] : 0.0f;
}

//  P.rb cells of row i from j = P.rb*bj: the largest (|u|+c)/dx + (|v|+c)/dy
//  of the wet cells (sflow_etimestep), the largest velocities, the number of
//  values that are not finite; four numbers per work item
SFL_INL void sfl_reduce(const sfl_par P, int bj, int i,
                        const device sfr *eta, const device sfr *el, const device sfr *dep,
                        const device sfr *U, const device sfr *V, const device sfl_u8 *wet,
                        const device sfr *rdx, const device sfr *rdy, device sfr *red, const device sfr *met,
                        const device sfr *lid)
{
    const int nb = (P.ny + P.rb - 1)/P.rb;
    const int j0 = P.rb*bj;
    const int j1 = j0+P.rb<P.ny ? j0+P.rb : P.ny;
    sfr sg = 0.0f, um = 0.0f, vm = 0.0f, bad = 0.0f;

    for(int j=j0; j<j1; ++j)
    {
        const int q = sfl_q(i,j,P.nj);
        const sfr u = sfl_abs(U[q]), v = sfl_abs(V[q]);
        const sfr c = sfl_sqrt(P.g*(sfl_max(sfl_wl(eta[q],el[q],dep[q]),P.wdc) + (P.rig!=0 ? lid[q] : 0.0f)));
        sfr s = (u + c)*rdx[i+3] + (v + c)*rdy[j+3];

        //  curvilinear grid (sflow_curv::sigma): the mean vectors of the opposite faces of the cell
        if(P.curv!=0)
        {
            const int m = 7*q, mw = 7*(q-P.nj), ms = 7*(q-1);
            const sfr s1x = 0.5f*(met[m]+met[mw]), s1y = 0.5f*(met[m+1]+met[mw+1]);
            const sfr s2x = 0.5f*(met[m+3]+met[ms+3]), s2y = 0.5f*(met[m+4]+met[ms+4]);
            const sfr l1 = sfl_sqrt(s1x*s1x + s1y*s1y), l2 = sfl_sqrt(s2x*s2x + s2y*s2y);
            const sfr ar = met[m+6];

            s = 0.0f;
            s += l1>0.0f ? (sfl_abs(U[q]*s1x + V[q]*s1y)/l1 + c)*l1/ar : 0.0f;
            s += l2>0.0f ? (sfl_abs(U[q]*s2x + V[q]*s2y)/l2 + c)*l2/ar : 0.0f;
        }
        const int w = int(wet[q]);
        const sfr t = eta[q] + U[q] + V[q];

        sg = (w==1 && s>sg) ? s : sg;
        um = (w==1 && u>um) ? u : um;
        vm = (w==1 && v>vm) ? v : vm;
        bad = (t - t)==0.0f ? bad : bad + 1.0f;
    }

    const int r = 4*(i*nb + bj);
    red[r] = sg;
    red[r+1] = um;
    red[r+2] = vm;
    red[r+3] = bad;
}

)

#undef device

//  the kernels and the arrays of a launch, in the order of the kernel's
//  arguments
enum sfl_kernel {SFK_XFACE=0, SFK_YFACE, SFK_LIMIT, SFK_ETA, SFK_WETDRY_A, SFK_WETDRY_B, SFK_MOM,
                 SFK_WALLX, SFK_WALLY, SFK_REDUCE, SFK_DRY, SFK_N};

struct sfl_launch
{
    int k;
    int na;
    int a[32];
    int gx, gy;      // kernels of the semi-implicit step (sflow_device_si_kernels.h): their grid of work items
    int one=0;       // 1: one group of gx work items that wait for each other between the phases of the kernel
                     // (SFL_BARRIER); the host runs it as one work item (P.tg 1)
};

//  the grid of work items of a kernel (fast index, slow index)
inline void sfl_grid(int k,int nx,int ny,int rb,long &gx,long &gy)
{
    gx=ny; gy=nx;
    if(k==SFK_XFACE) gy=nx+1;
    if(k==SFK_YFACE) gx=ny+1;
    if(k==SFK_WALLX) gy=3;
    if(k==SFK_WALLY) gx=3;
    if(k==SFK_REDUCE) gx=(ny+rb-1)/rb;
}

//  The kernels in loops on the CPU (the reference device), in both
//  precisions: rows r0 .. r1-1 of the slow index of launch L; base and off
//  give the arrays.  The loops over the fast index have no branches and
//  vectorise.
#if defined(__clang__)
#define SFL_SIMD _Pragma("clang loop vectorize(assume_safety)")
#else
#define SFL_SIMD _Pragma("omp simd")
#endif

#define SFL_HOST_LOOPS                                                                                        \
inline void sfl_run(const sfl_par &P,const sfl_launch &L,char *base,const long *off,int r0,int r1)           \
{                                                                                                             \
    if(L.k>=SFK_N){sfl_run_si(P,L,base,off,r0,r1); return;}                                                   \
    sfr *f[32];                                                                                               \
    sfl_u8 *b[32];                                                                                            \
    for(int n=0;n<L.na;++n){f[n]=(sfr*)(base+off[L.a[n]]); b[n]=(sfl_u8*)(base+off[L.a[n]]);}                \
                                                                                                              \
    if(L.k==SFK_XFACE)                                                                                        \
    for(int gi=r0;gi<r1;++gi)                                                                                 \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int j=0;j<P.ny;++j)                                                                               \
        sfl_xface(P,j,gi,f[0],f[1],f[2],f[3],f[4],f[5],b[6],f[7],f[8],f[9],f[10],b[11],f[12],f[13],f[14],f[15],f[16],f[17],b[18]);     \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_YFACE)                                                                                        \
    for(int i=r0;i<r1;++i)                                                                                    \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int gj=0;gj<P.ny+1;++gj)                                                                          \
        sfl_yface(P,gj,i,f[0],f[1],f[2],f[3],f[4],f[5],b[6],f[7],f[8],f[9],f[10],b[11],f[12],f[13],f[14],f[15],f[16],f[17],b[18]);     \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_LIMIT)                                                                                        \
    for(int i=r0;i<r1;++i)                                                                                    \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int j=0;j<P.ny;++j)                                                                               \
        sfl_limit(P,j,i,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9]);                                             \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_ETA)                                                                                          \
    for(int i=r0;i<r1;++i)                                                                                    \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int j=0;j<P.ny;++j)                                                                               \
        sfl_eta(P,j,i,f[0],f[1],f[2],f[3],f[4],f[5],b[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14]);             \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_WETDRY_A)                                                                                     \
    for(int i=r0;i<r1;++i)                                                                                    \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int j=0;j<P.ny;++j)                                                                               \
        sfl_wetdry_a(P,j,i,f[0],f[1],f[2],b[3],b[4],b[5],b[6]);                                               \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_WETDRY_B)                                                                                     \
    for(int i=r0;i<r1;++i)                                                                                    \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int j=0;j<P.ny;++j)                                                                               \
        sfl_wetdry_b(P,j,i,f[0],f[1],f[2],b[3],b[4],b[5],b[6],b[7]);                                          \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_MOM)                                                                                          \
    for(int i=r0;i<r1;++i)                                                                                    \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int j=0;j<P.ny;++j)                                                                               \
        sfl_mom(P,j,i,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],b[13],b[14],       \
                f[15],f[16],f[17],f[18],f[19],f[20],f[21],f[22],b[23],f[24],f[25],f[26],f[27],f[28],f[29]);                           \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_WALLX)                                                                                        \
    for(int s=r0;s<r1;++s)                                                                                    \
    for(int j=0;j<P.ny;++j)                                                                                   \
    sfl_edge_x(P,j,s,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],b[9],f[10],f[11]);                                                 \
                                                                                                              \
    if(L.k==SFK_WALLY)                                                                                        \
    for(int i=r0;i<r1;++i)                                                                                    \
    for(int s=0;s<3;++s)                                                                                      \
    sfl_edge_y(P,s,i,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],b[9],f[10],f[11]);                                                 \
                                                                                                              \
    if(L.k==SFK_DRY)                                                                                          \
    for(int i=r0;i<r1;++i)                                                                                    \
    {                                                                                                         \
        SFL_SIMD                                                                                              \
        for(int j=0;j<P.ny;++j)                                                                               \
        sfl_dry(P,j,i,f[0],f[1],f[2],f[3],b[4],f[5],f[6]);                                                              \
    }                                                                                                         \
                                                                                                              \
    if(L.k==SFK_REDUCE)                                                                                       \
    for(int i=r0;i<r1;++i)                                                                                    \
    for(int bj=0;bj<(P.ny+P.rb-1)/P.rb;++bj)                                                                  \
    sfl_reduce(P,bj,i,f[0],f[1],f[2],f[3],f[4],b[5],f[6],f[7],f[8],f[9],f[10]);                                    \
}

//  (instantiated in sflow_device_si_kernels.h, after the kernels of the semi-implicit step)

#endif
