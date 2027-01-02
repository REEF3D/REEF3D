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

#ifndef HYDRO_SFLOW_GROUND_H_
#define HYDRO_SFLOW_GROUND_H_

#include"increment.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"hydro_raster.h"
#include<fstream>
#include<string>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;
class si_eta2D;
class solver2D;

/*--------------------------------------------------------------------
REEF3D::HYDRO: groundwater below SFLOW (R 130 1)

One unconfined aquifer (Dupuit) with the head phi(x,y), in exchange with the water of SFLOW:

    d/dt [ Vg(phi) + Vs(phi) ] = div( K D grad phi ) + r

  Vg   water in the ground per area, Sy (min(phi, zg) - zb)
  Vs   water on the ground per area, max(phi - zg, 0): where the ground is full the head is the level of the surface water
  D    height of the head above the base, phi - zb: beside a river or a sea the banks conduct over the whole wet height
  zg   ground (bed + A 244, the film SFLOW leaves);  zb base of the aquifer
Seepage faces, springs, the losses of a river into its banks and what a polder gets through its dike follow from this one
balance, without a coefficient for the exchange. Subgrid bathymetry (A 237 1): Vg and Vs from the raster in the cell.

Surface water above ground that is not full (rain, a flood on dry land): it goes down at the rate of R 30 where that is
set, else at the vertical conductivity with the gradient 1 + h/(zg - phi), until the ground is full. Rain and ponds that
SFLOW lost to the soil before (R 30) are the recharge of the water table now. No delay by the unsaturated zone.

Input: groundwater.dat in the case folder, world coordinates, levels in the datum of the bed, # comment
  conductivity K | file.asc     [m/s] (needed)
  vertical K | file.asc         [m/s], default: conductivity
  yield Sy | file.asc           drainable porosity, default 0.2
  base z | file.asc             bottom of the aquifer (needed)
  level z | file.asc            water table at the start, not above the ground; default: the still water level (F 60)
  recharge r                    [mm/h], from below or through sealed ground, < 0 a loss
  side west|east|south|north z | file.dat    a given head at this side of the grid, or a file with lines "t z". The other
                                sides are closed for the groundwater
  drain x1 y1 x2 y2 z c         drains or ditches in a box: c (phi - z) [m/s] above the level z, c [1/s], pumped away
  well x y Q                    [m3/s], < 0 abstraction, > 0 injection

Numerics: backward Euler, no limit on the time step; Newton iteration for Vg + Vs, D from the last iterate, the multigrid of
the eta system (si_eta2D). A step of its own over several steps of SFLOW: until 1 mm of water can have passed the ground
with the largest conductivity (at most 300 s). Volumes from the fluxes of the solution: exact to round-off, whatever the
tolerance. A face draws no water from a cell whose ground is empty.

Budget: down counts as infiltration, up as sources in REEF3D-SFLOW-Hydro-Budget.dat. The ground has its own in
REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Groundwater.dat (R 90). Output: water_table [m, datum of the bed] in the .vtp files.
Checkpoints. One Cartesian grid, any number of ranks, explicit or semi-implicit SFLOW. Not with multi-block grids, mesh
refinement, curvilinear grids and the catchment model (R 100 2)
--------------------------------------------------------------------*/

class hydro_sflow_ground : public increment
{
public:
    hydro_sflow_ground(lexer*, fdm2D*, ghostcell*);
    virtual ~hydro_sflow_ground();

    // the largest water depth [m, per cell area] that can go down in a cell during the step; pw: share of the cell under water,
    // fs: infiltration depth of R 30 (< 0: not set), rain: rain depth of the step
    double capacity(fdm2D*, int ii, int jj, double pw, double fs, double rain, double dt);
    void take(int ii, int jj, double d) {B(ii,jj) += d;}

    // after the losses of hydro_sflow: WL, eta, UH, VH, WH and hydro_sflow::L; up, down: the volumes [m3] of the step, all ranks
    void step(lexer*, fdm2D*, ghostcell*, double &up, double &down);
    void output(lexer*, bool due);

    std::vector<double> state() const;
    bool restore(const std::vector<double>&);

    slice4 H;       // head, relative to the still water level as eta [m]
    slice4 W;       // water in the ground per cell area [m]
    slice4 B;       // water on its way down since the last step of the ground [m]

private:
    struct side {bool on = false; std::vector<double> t, z; double now = 0.0;};
    struct drain {double x1, y1, x2, y2, z, c;};
    struct well {double x, y, Q; int i, j; bool here;};

    void stop(lexer*, ghostcell*, const std::string&) const;
    void read(lexer*, ghostcell*);

    // of a cell at the head h (relative): water on the ground, its share, water in the ground
    double surf(fdm2D*, int ii, int jj, double h);
    double wet(fdm2D*, int ii, int jj, double h);
    double ground(fdm2D *b, int ii, int jj, double h) {return Sy(ii,jj)*(h - surf(b,ii,jj,h) - zb(ii,jj));}
    double full(fdm2D*, int ii, int jj);
    // surface water above ground that is not full up to its level e
    bool perched(fdm2D *b, int ii, int jj, double e) {return ground(b,ii,jj,e) - W(ii,jj) - B(ii,jj) > 2.0e-3*Sy(ii,jj);}
    double level(fdm2D*, int ii, int jj);     // of the surface water, the ground (its lowest point) where there is none
    double thick(int ii, int jj, double h) {return std::max(h - z0(ii,jj),0.0);}

    slice4 K, Kv, Sy, z0, zb, dc, dz;       // z0: base of the input, zb: not above the bed; dc, dz: conductance, level of the drains
    slice4 ref, S0, phi, dphi, D, stand, rhs, react, q0;
    slice1 kx, ax;
    slice2 ky, ay;
    side sd[4];                             // west, east, south, north
    std::vector<drain> drains;
    std::vector<well> wells;
    double film, wd, rech, tacc, dtmax;
    int iter;

    si_eta2D *psi;
    solver2D *psolv;

    // cumulative volumes [m3], the same on all ranks
    double Vdown = 0.0, Vup = 0.0, Vrech = 0.0, Vside = 0.0, Vdrain = 0.0, Vwell = 0.0, V0 = 0.0, V = 0.0;
    std::ofstream out;
};

#endif
