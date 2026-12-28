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


#ifndef SEASTATE_SFLOW_H_
#define SEASTATE_SFLOW_H_

#include"seastate_coupling.h"

class fdm2D;
class sflow_amr;

using namespace std;

/*--------------------------------------------------------------------
REEF3D::SEASTATE <-> SFLOW coupling (A 10 2, A 750 1)

The SFLOW host of seastate_coupling (formulations there):

  start        every SFLOW step, before the momentum step: environment
               (SFLOW eta, WL, U, V), wave step when due, wave force
  u_source     wave force in the SFLOW momentum right-hand side, every
  v_source     RK stage
  mass_source  -div(M) in the continuity (vortex force, A 751 2)
  ghostcells   surfbeat (A 770 1): long-wave ghost cells at the x- side
               (called in sflow_momentum_func::ghostcells after the
               velocity boundary conditions, so that WL, UH, VH of the
               ghost cells follow)
  flux_bc      surfbeat: fluxes through the x- faces from the ghost
               state (called at the end of sflow_HLL::flux_bc)
Curvilinear and multi-block grids (G 50): the remote waves only (A 750 2,
SEASTATE on its own grid). The host maps between its grids and the wave
grid at the physical cell centres (seastate_coupling_grids.cpp); on a
multi-block grid every block has a seastate_sflow of its own that holds
its wave fields (Fw, Gw, divM, Hs, Tp; no wave model), so the momentum and
the eta system of the block apply them as level 0 does. The set-up
exchange waits for the blocks (attach, after sflow_amr::ini).
Subgrid bathymetry (A 237 1): sub_source instead of u_source, v_source and mass_source (sflow_subgrid.h).
--------------------------------------------------------------------*/

class seastate_sflow : public seastate_coupling
{
public:
    seastate_sflow(lexer*, fdm2D*, ghostcell*);
    virtual ~seastate_sflow() = default;

    void ini(lexer*, fdm2D*, ghostcell*);

    // multi-block grid (G 50 1): the blocks of sflow_amr (after its ini) get their seastate_sflow, then the set-up
    // exchange with the remote waves
    void attach(lexer*, fdm2D*, ghostcell*, sflow_amr*);

    // every SFLOW step, before the momentum step: wave step when due
    void start(lexer*, fdm2D*, ghostcell*);

    // SFLOW momentum right-hand side (every RK stage) and continuity source (A 751 2)
    void u_source(lexer*, fdm2D*);
    void v_source(lexer*, fdm2D*);
    void mass_source(lexer*, fdm2D*, slice&);

    // subgrid bathymetry (A 237 1): the wave force and the vortex terms of the cells per area [m^2/s^2]. The momentum puts
    // them on its faces with the wet share of the face (sflow_momentum_SI::si_assemble); u_source, v_source then only
    // add the mixing, which works with the volumes
    void sub_source(lexer*, fdm2D*, slice &X, slice &Y);

    // vortex force (A 751 2): J - u div(M) of cell (ii,jj) with the current of the stage [m^2/s^2],
    //   J = chi (M_y, -M_x),  chi = dV/dx - dU/dy
    // the gradients from the face means of the wet cells (the own value next to a wall or a dry cell)
    void vortex(lexer*, fdm2D*, int ii, int jj, double &fx, double &fy);

    // lateral mixing by the breaking waves: div(h nu grad u) of cell (ii,jj) with the current of the stage [m^2/s^2],
    // nu = h Vbr. Flux form, h nu of a face the mean of the two cells times the smaller depth; none through a wall or to
    // a dry cell. h nu of a face stays below the limit of the explicit step
    void mixing(lexer*, fdm2D*, int ii, int jj, double &fx, double &fy);

    // long-wave boundary (surfbeat): ghost cells of the x- side, and the x- face fluxes
    // (physical flux of the ghost state, as at SFLOW inflow boundaries; SFLOW takes the
    // other boundary faces as walls)
    void ghostcells(lexer*, fdm2D*);
    void flux_bc(lexer*, fdm2D*, int ipol, slice &Fx);

private:
    // the grids of a curvilinear or multi-block host on this rank (level 0 first)
    void host_grids(lexer*, fdm2D*, std::vector<seastate_host_grid>&);

    sflow_amr *pamr = nullptr;      // multi-block grid: the blocks
    bool pending = false;           // the set-up exchange waits for the blocks (attach)
};

#endif
