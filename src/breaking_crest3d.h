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

#ifndef BREAKING_CREST3D_H_
#define BREAKING_CREST3D_H_

#include"increment.h"
#include<vector>
#include<functional>
#include<fstream>

class lexer;
class ghostcell;
class slice;

using namespace std;

// Crest tracking for the breaking onset B = u_s/C (Barthelemy et al. 2018) on the free surface of FNPF and NHFLOW,
// without a preferred direction (waves in any direction on the horizontal grid) and without gathering the surface.
//
// 1. crest points: a cell is a crest point when eta is a maximum along the ridge normal n, the eigenvector of the
//    most negative curvature of eta (Hessian; 2D grids: n = x). Sub-grid position and crest elevation from the
//    parabola through eta at -d, 0, +d along n (bilinear values), d the distance across one cell along n.
//    The sign of n follows the crest point of the last step it continues, a new one takes the sign of u_s.n.
// 2. tracking: a crest moves less than one cell per step, so every crest point continues the crest point of the
//    last step nearest to its predicted position (moved by C dt along n) within two cells (same orientation). The breaking
//    of a crest point goes on in one crest point, the nearest to its predicted position; the others are its neighbours
//    along the crest and have to reach the onset themselves. When no point continues it, or a higher maximum has formed
//    ahead of it, one point on its front face takes over its breaking (and its C until it has its own): when a breaking
//    crest turns into a bore (NHFLOW), the maximum jumps from the collapsing crest to the top of the bore ahead of it. The crest points within reach of a subdomain border are
//    exchanged between the ranks, so the result does not depend on the decomposition. The crest speed C is the
//    least-squares slope of the positions projected on n (samples every quarter cell of travel, up to 8, C from
//    at least 4), B = u_s.n / C.
// 3. rays: the crest points with B > 0.5 or breaking are gathered. Along each ray x_c + s n every rank samples its
//    own part of the surface (every half cell): the first minimum ahead and behind (troughs; a dry sample ends the
//    ray), the crest-to-trough height H, the water depths at crest and trough, the largest front-face slope, and the
//    caller's dissipation per unit viscosity along the painted interval [-s_back, s_ahead]. Minima, maxima and
//    sums over the ranks; every rank then has the same numbers for every ray.
// 4. state: onset at B > Bon (deep and intermediate water, C^2/(g h) < 0.6-0.9 and 2 pi h/L > 0.8-1.4:
//    Bon - BonN/sqrt(L/d), L/d at least 30) with H > Hmin
//    and C > Cmin c_lin, c_lin the linear phase speed at the crest depth for
//    the period of the generated waves (or k = 2 pi/L): no onset of short waves riding on the waves, end when the largest front-face slope falls below slope_end (not in the
//    step of onset). Strength per unit crest length eps (caller), viscosity nu = eps / (dissipation per nu),
//    at most |C| (s_back + s_ahead).
// 5. painting: cells within 1.5 cells of a ray, with the projection s of their centre on [-s_back, s_ahead],
//    take max(vb, nu S(s)), S the sin^2 ramp over the first and last 10 % of the interval; flags on the interval
//    +- 2 cells.
//
// Cartesian grids (geo_curv 0), uniform or stretched.
//
// Mesh refinement (FNPF A 350 4/5, NHFLOW A 550 4/5 with G 1): the same steps over a list of grids (bc3_grid), level 0 and
// the patches of this rank, one crest tracking for the hierarchy. A crest point is found on the finest grid at its
// position (d, the resolution correction N = L/d and u_s are those of that grid; a patch also looks into the first cells
// around it that the coarser grid fills, so that no crest is missed while it crosses the edge), and it continues a
// crest point of any grid of the last step. The rays sample the finest grid at every sample, and every grid is painted
// in its own cells. paint() paints one grid from the rays of the last call, moved on by C times a time shift for the
// steps of a finer level within the step of level 0 (G 7 1).

struct bc3_point
{
    double x=0.0, y=0.0, nx=1.0, ny=0.0;   // crest position, unit ridge normal (direction of travel)
    double eta=0.0, us=0.0, wl=0.0, d=0.0; // crest elevation, u_s.n, total water depth at the crest, step along n
    double C=0.0, B=0.0, b=0.0, ton=-1.0e20;
    double eps=0.0, nu=0.0, dpn=0.0, H=0.0, ht=0.0, L=0.0, sa=0.0, sb=0.0, sback=0.0, kw=0.0;
    long long id=0;
    int state=0, hasC=0, nh=0, nbh=0, i=0, j=0, rank=0;
    double th[8], xh[8], yh[8];            // position samples (t, x, y), oldest first
    double tb[8], bh[8];                   // B samples (t, B)
    // model 5 (A 350 5, A 550 5): breaker scales frozen at onset, the B samples of the window |B - Bth| < win for
    // Gamma = T_b dB/dt (sums of t - g0, B, (t - g0)^2, (t - g0) B), the absorbing pressure and the mechanism
    double Lb=0.0, Hb=0.0, cb=0.0, Tb=0.0, Gam=0.0, g0=0.0, gs[5]={0.0,0.0,0.0,0.0,0.0}, nua=0.0, dpa=0.0, wdeep=0.0;
    int gclosed=0, mech=0;                 // window closed (B above it after onset); 0 viscosity, 1 absorbing pressure
    int grid=0, ser=0;                     // the grid of the list that found it, its number on its rank in this step
};

// a grid of the tracking: level 0, or a patch of the mesh refinement
struct bc3_grid
{
    lexer *p = nullptr;
    int i0=0, i1=0, j0=0, j1=0;            // its own cells (without the cells filled around a patch)
    const char *cov = nullptr;             // per slice cell: 1 covered by a finer patch, 2 a filled cell around the patch that
                                           // no patch of its level holds; nullptr: none (level 0 without refinement)
    slice *eta=nullptr, *us=nullptr, *vs=nullptr, *WL=nullptr, *phi=nullptr;
    const int *zone = nullptr;             // per slice cell, 1: no crests; nullptr: none
    const std::vector<double> *box = nullptr;   // boxes xs, xe, ys, ye without crests; nullptr: none
    // painted fields (rays, paint)
    slice *vb=nullptr, *kw=nullptr, *pa=nullptr, *vbd=nullptr, *kwd=nullptr, *Hout=nullptr;
    int *brk = nullptr;
    double pacap = 1.0e20;                 // largest absorbing-pressure coefficient on this grid
    bool paint = true;                     // painted by rays (otherwise by the caller with paint)
};

// the state of the tracking between two steps (a repeated time step, checkpoints)
struct bc3_state
{
    std::vector<bc3_point> pts, halo, cand;
    long long nextid = 0;
    double tprev = -1.0e20, deepest_onset = -1.0e20;
    int nbreak = 0;
};

typedef std::function<double(const bc3_point&, int, double, double)> bc3_fn;   // integrand (point, grid of the list, x, y)

class breaking_crest3d : public increment
{
public:
    breaking_crest3d(lexer*);
    virtual ~breaking_crest3d();

    // parameters
    double Bon = 0.85;          // onset B
    double BonN = 0.0;          // deep and intermediate water: onset at Bon - BonN/sqrt(N), N = L/d cells per crest wavelength
    double Bcand = 0.5;         // rays and log for B above this
    double slope_end = 0.1405;  // tan(8 deg)
    double Hmin = 0.0;          // smallest crest-to-trough height
    double Cmin = 0.5;          // onset only for crests travelling at least at Cmin of the linear phase speed
    double Tdom = 0.0;          // period of the generated waves (0: unknown, the phase speed from k = 2 pi / L)
    double Treg = 0.0;          // period of regular generated waves (0: irregular or none): crest wavelength L at least the linear one
    int deep = 1;               // deep-water strength: 1 b(Gamma) (Derakhti et al. 2018), 2 (model 5) b(S) (Romero et al. 2012), 0 off
    // model 5 (A 350 5, fnpf_breaking_barthelemy.cpp): breaker scales at onset from linear dispersion at k_b = 2 pi / L
    // (c_b, T_b), b from the breaker slope (deep 2) or from Gamma = T_b dB/dt fitted over |B - Bth| < win (deep 1),
    // b <= bmax, eps = b c_b^5/g, a deep-water breaker active for tau T_b and dissipated by an absorbing surface
    // pressure, one event per steepening; bores (shallow water) as model 4. BonN fades out between N = 120 and 200.
    int model = 4;
    double win = 0.03;          // half width of the B window of the Gamma fit
    double tau = 0.75;          // active breaking duration / T_b (deep-water breakers)
    double bmax = 0.068;        // largest b
    double nuacap = 1.0e20;     // largest absorbing-pressure coefficient (explicit term: 0.25 dx/dt, caller)
    double Slim = 0.44;         // limiting slope k H/2 (Stokes); onset above 1.25 Slim whatever B, no end above Slim
    double fvisc = 1.0;         // model 5, deep-water breakers: share of eps dissipated by the viscosity (the rest: pressure)

    // one tracking step at time t: eta, horizontal surface velocity (us, vs), total water depth WL, wet flags,
    // zone (int per slice cell, 1: no crests, may be nullptr). With the velocity potential at the surface (phi,
    // FNPF) u_s.n is the derivative of the parabola of phi along n at the crest, otherwise the parabola of
    // (us, vs).n through -d, 0, +d at the crest.
    void detect(lexer*, ghostcell*, slice &eta, slice &us, slice &vs, slice &WL, int *zone, double t, slice *phi=nullptr);

    // rays of the candidates, state, strength and painting.
    //   sback(point)              length of the interval behind the crest that is painted (0: crest to trough)
    //   integrand(point, x, y)    dissipation per unit viscosity, crest length and ray length at (x, y)
    //   epsf(point)               strength per unit crest length
    //   integrand_pa(point, x, y) model 5: dissipation per unit absorbing-pressure coefficient (eta_t^2); pa its field
    // vb: viscosity (max), brk: flags 1, kw: wavenumber 2 pi / L of the ray of the largest viscosity (may be nullptr);
    // vbd, kwd (model 5, NHFLOW A 550 5): the viscosity and wavenumber of the deep-water breakers (mech 1) in their own
    // fields, without brk (nullptr: in vb with the others)
    void rays(lexer*, ghostcell*, slice &eta, slice &WL, double t,
              const std::function<double(const bc3_point&)> &sback,
              const std::function<double(const bc3_point&, double, double)> &integrand,
              const std::function<double(const bc3_point&)> &epsf,
              slice &vb, int *brk, slice *kw,
              const std::function<double(const bc3_point&, double, double)> *integrand_pa=nullptr, slice *pa=nullptr,
              slice *vbd=nullptr, slice *kwd=nullptr);

    // the same over a list of grids (level 0 first), multi: with mesh refinement (the same on all ranks), gall: the
    // patches may lie on any rank (G 40 1)
    void detect(lexer*, ghostcell*, const std::vector<bc3_grid>&, double t, bool multi, bool gall);
    void rays(lexer*, ghostcell*, const std::vector<bc3_grid>&, double t,
              const std::function<double(const bc3_point&)> &sback, const bc3_fn &integrand,
              const std::function<double(const bc3_point&)> &epsf, const bc3_fn *integrand_pa, bool multi);
    void paint(lexer*, const bc3_grid&, double shift, bool multi);
    // level 0 as a grid of the list, its own cells the whole subdomain
    static bc3_grid grid0(lexer*);

    // NHFLOW A 577: crest-to-trough height H of the breaking rays painted with the flags (largest), nullptr: none
    slice *Hout = nullptr;

    // the rays of the last call (all ranks have them) and the number of breaking crest points
    std::vector<bc3_point> cand;
    int nbreak = 0;

    // still-water depth (eta - WL taken positive down) of the deepest onset so far
    double deepest_onset = -1.0e20;

    // crest log (P 59 1): rank 0 writes the candidates
    void log(lexer*, double t, const char *file);

    // the state between two steps: a copy (a time step that is repeated, FNPF A 406) and a list of doubles for every
    // rank (checkpoints P 48, I 45). blobs: the list of this rank (same decomposition), else those of all ranks of the
    // checkpoint: every rank keeps the crest points of its subdomain, the others are candidates of the next matching
    void save(bc3_state&) const;
    void restore(const bc3_state&);
    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(lexer*, const std::vector<std::vector<double>> &blobs, bool same);

    // bilinear value of a slice at (x, y); valid within one cell outside the own subdomain
    double ip(lexer*, slice&, double x, double y);
    // cell containing (x, y) (own cells and ghosts), -1e9 when outside
    int cell_i(lexer*, double x);
    int cell_j(lexer*, double y);
    bool own(lexer*, double x, double y);

private:
    std::vector<bc3_point> pts, prev, halo;   // crest points of this step, of the last step, neighbours' of the last step
    long long nextid = 0;
    double tprev = -1.0e20;   // time of the last detect
    int nproc = 1, rank = 0;
    std::ofstream logf;

    bool wetcell(lexer*, int, int);
    
    // the sides of the domain that are walls (1: x-, 2: x+, 3: y-, 4: y+; no inflow / outflow cells on any rank),
    // set at the first rays(): a ray that reaches a wall slides along it instead of ending there
    int wallside[5] = {-1,0,0,0,0};
    void walls(lexer*, ghostcell*);
    bool clampxy(lexer*, double &x, double &y);
    double celld(lexer*, int, int, double, double);
    void range(lexer*, const bc3_grid&, bool all, const bc3_point&, double dir, double ds, int &m0, int &m1, double mg);
    void fetch_halo(lexer*, const std::vector<bc3_grid>&);
    void exchange_halo(lexer*, const std::vector<bc3_grid>&, bool multi, bool gall);
    // (x, y) in an own cell of the grid that no finer patch covers
    bool leaf(const bc3_grid&, double x, double y, bool multi);
    // an edge of the refinement within two coarse cells of the cell (i,j) along (nx, ny)
    bool near_edge(lexer*, const bc3_grid&, int i, int j, double d, double nx, double ny);
    double reach0(lexer*);
    bool reach(const std::vector<bc3_grid>&, const bc3_point&, double r);
    double gcell(const bc3_grid&, double x, double y, double nx, double ny);
};

#endif
