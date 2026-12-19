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

#ifndef FNPF_IWAVE_H_
#define FNPF_IWAVE_H_

#include"increment.h"
#include"slice4.h"
#include"vtp3D.h"
#include"reefmg_core.h"
#include<vector>
#include<fstream>

class lexer;
class fdm_fnpf;
class ghostcell;
class lagoon_output;

using namespace std;

//  REEF3D::FNPF two-layer (internal wave) model, A 450 1.
//
//  Two immiscible, inviscid layers of constant density, rho_u over rho_l
//  (R = rho_u/rho_l < 1), bounded by the free surface z = wd + eta and the
//  bed.  Following Latheef & Kong Yi Ting (OE 2026), each layer carries its
//  own velocity potential and its own sigma coordinate
//
//      sigma_l = (z - zb)/d_l ,   d_l = zeta - zb           lower layer
//      sigma_u = (z - zeta)/d_u , d_u = wd + eta - zeta     upper layer
//      zeta    = wd - h_u + eta_l                           interface
//
//  and the prognostic variables are the surface pair (eta, Phi_s) and the
//  interface pair (eta_l, psi = R phi_u^I - phi_l^I), all advanced in
//  Zakharov form.
//
//  The model is self-contained: it owns its vertical grids, metric terms,
//  potentials and multigrid hierarchy, and never touches the single-layer
//  sigma system (p->sig, p->ZN, c->Fi, c->M).  From REEF3D it uses only the
//  horizontal grid and decomposition (lexer, ghostcell), the bed, the
//  relaxation zones (B 96) and the gauges (P 51).  After every step the
//  surface is copied to c->eta and c->Fifsf, so the standard FNPF surface
//  output keeps working.
//
//  Laplace problem.  Both layers are stacked into one vertical line per
//  column:
//
//      k = 0 .. Nl-1        lower-layer nodes (bed node k=0)
//      k = Nl               interface node, unknown X = phi_u^I
//      k = Nl+1 .. Nl+Nu-1  upper-layer nodes
//      (k = Nl+Nu           free surface, Dirichlet Phi_s - not an unknown)
//
//  The lower interface value is eliminated with the dynamic condition,
//  phi_l^I = R X - psi, and the interface row is the sum of the two
//  layer equations at the interface with their ghost nodes removed by the
//  normal-flux continuity condition.  Every row therefore stays a 7-point
//  stencil that is tridiagonal in the vertical, so the whole two-layer
//  problem is one REEFMG (semicoarsening, vertical line relaxation) solve.
//  As in the single-layer FNPF Laplace, the sigma cross derivatives are
//  lagged into the right-hand side, with optional Picard iterations (A 463).

class fnpf_iwave : public increment, public sc_operator, private vtp3D
{
public:
    fnpf_iwave(lexer*, fdm_fnpf*, ghostcell*);
    virtual ~fnpf_iwave();

    void ini(lexer*, fdm_fnpf*, ghostcell*);
    void start(lexer*, fdm_fnpf*, ghostcell*);

    //  the volume of the two-layer grid into the LAGOON store (P 18), at the FNPF
    //  volume print times (P 20, P 30, P 35); called by printer_fnpf
    void print_volume(lexer*, ghostcell*, lagoon_output*);

    //  fourth-order operator for the Krylov iteration (A 470 4)
    void fine_apply(const sc_level&, const double*, double*) override;

private:

    // --- vertical grids and FD weights (fnpf_iwave_grid.cpp)
    void grid_ini(lexer*);
    static void fornberg(int m, double x0, const double *x, int n, double *c);
    static void polyweights(const double *x, int n, double x0, int m, bool hasd, double xd, double *w);

    // --- geometry, derivatives, boundary cells (fnpf_iwave.cpp)
    void geometry(lexer*, ghostcell*, slice&, slice&);
    void bc_slice(lexer*, ghostcell*, slice&);
    double ddx(lexer*, slice&, int, int);
    double ddy(lexer*, slice&, int, int);
    double ddxx(lexer*, slice&, int, int);
    double ddyy(lexer*, slice&, int, int);

    // --- Laplace (fnpf_iwave_laplace.cpp)
    void laplace(lexer*, ghostcell*, slice&, slice&, slice&, slice&);
    void assemble(lexer*, slice&, slice&, slice&, slice&);
    void solution_halo(lexer*);
    void velocities(lexer*, ghostcell*, slice&, slice&, slice&, slice&);
    double phiL(int, int, int, slice&);   // lower-layer node value, 0..Nl
    double phiU(int, int, int, slice&);   // upper-layer node value, 0..Nu
    double row4(lexer*, int, int, int, const double*, slice&, slice&);

    // --- time stepping (fnpf_iwave.cpp)
    void rhs(lexer*, ghostcell*, slice&, slice&, slice&, slice&, slice&, slice&, slice&, slice&);
    void stage(lexer*, ghostcell*, double, slice&, slice&, slice&, slice&);
    void filter(lexer*, ghostcell*, slice&);

    // --- wave theory and relaxation (fnpf_iwave_theory.cpp)
    void theory_ini(lexer*, ghostcell*);
    void theory(lexer*, double, double, double, double&, double&, double&, double&);
    void relax(lexer*, ghostcell*, double, slice&, slice&, slice&, slice&);
    void relax_ini(lexer*, ghostcell*);
    double rampf(double);

    // --- output (fnpf_iwave_print.cpp)
    void print_ini(lexer*, ghostcell*);
    void print(lexer*, fdm_fnpf*, ghostcell*);
    void print_gauges(lexer*, ghostcell*);
    void print_slice(lexer*, ghostcell*);
    void print_section(lexer*, ghostcell*);
    void print_vtp(lexer*, fdm_fnpf*, ghostcell*);
    struct vtpfield { const char *name; slice *f[3]; int nc; };
    void vtp_write(lexer*, fdm_fnpf*, ghostcell*, const char*, double, slice&, const std::vector<vtpfield>&);
    void energy(lexer*, ghostcell*);

    // --- parameters
    double hu, R, g, wd;
    int Nu, Nl, NZ, stretch, wtype, mode, fullini, picard, filtn;
    double amp, wT, xs, tramp, dtprint;

    // --- vertical grids: node coordinates and 3-point weights at every node
    std::vector<double> sgl, sgu;          // sigma_l[0..Nl], sigma_u[0..Nu]
    std::vector<double> l1m,l10,l1p, l2m,l20,l2p;   // lower, interior nodes
    std::vector<double> u1m,u10,u1p, u2m,u20,u2p;   // upper, interior nodes
    double wS[6], wIU[6], wIL[6], wB[6];   // one-sided d/dsigma: surface, interface (upper, lower), bed
    int nS, nIU, nIL, nB;

    // fourth-order vertical operator (A 470 4), solved by the REEFMG Krylov
    // iteration with the second-order V-cycle as preconditioner:
    // window start and 5-point weights of d/dsigma and d2/dsigma2 at every node,
    // Hermite weights at the bed (nodes 0..3 plus the Neumann derivative)
    int vorder, npt;
    std::vector<int> lol, lou;
    std::vector<double> h1l, h2l, h1u, h2u;
    double hb2[4], hb2d;
    bool first_solve;
    lexer *pl;
    slice *curf, *curs;          // Phi_s and psi of the current solve

    // --- prognostic variables and RK4 storage
    slice4 eta, fis, etal, psi;
    slice4 eta0, fis0, etal0, psi0;
    slice4 Ke, Kf, Kl, Kp;             // tendencies of the current stage
    slice4 Se, Sf, Sl, Sp;             // RK4 accumulators
    slice4 es, fs, ls, ps;             // stage values

    // --- geometry and diagnostics
    slice4 bed, du, dl;
    slice4 ex,ey,exx,eyy, lx,ly,lxx,lyy, bx,by,bxx,byy;
    slice4 X, ws, wu, wl;              // phi_u^I, w at the surface, w at the interface (upper, lower)
    slice4 rgen, rbeach;               // relaxation weights

    // --- REEFMG
    reefmg_core mg;
    int solve_mode;
    double tsolve;
    int nsolve, itsum;

    // --- theory
    double kw, ww, cw, asurf, ai;      // wave number, frequency, celerity, surface and interface amplitude
    double c0, alpha, beta, lam, gam;  // KdV
    double xmin, xmax, ymin, ymax;
    double Gu, Gl;                     // regular wave: potential factors at the surface / interface
    double hlth;                       // lower-layer depth of the theory
    double mugen, mubeach;             // relaxation rates of the two zones

    // --- output
    ofstream gout, eout;
    int ngauge;
    std::vector<int> giloc, gjloc, gflag;
    double tprint;
    int nprint;
    double tvtp;
    int nvtp;
    int nvol;
    slice4 vx1,vy1,vz1,vx2,vy2,vz2,vx3,vy3,vz3,phl;   // VTP velocity fields, phi_l^I
    double E0;
};

#endif
