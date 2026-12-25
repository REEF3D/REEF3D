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

#ifndef HYDRO_SFLOW_SEWER_H_
#define HYDRO_SFLOW_SEWER_H_

#include"hydro_sewer.h"
#include"increment.h"
#include<fstream>
#include<string>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;
class slice;

/*--------------------------------------------------------------------
REEF3D::HYDRO: the sewer network (hydro_sewer) coupled with SFLOW, R 120 1

Input files in the case folder:
  hydro_sewer.inp           the network, SWMM format (hydro_sewer_inp.cpp), COORDINATES in world coordinates
  hydro_sewer_inlets.dat    optional, one line per gully or manhole cover (# comment):
      inlet  x y  node  L A  [blocked]   gully at (x,y), into a node or * (the nearest manhole): length of the rim that
                                         water can flow over L [m], open area A [m2], blocked fraction 0..1
      cover  node  D  m  [cw cd]         manhole with a cover of diameter D [m] and mass m [kg], 0: open.
                                         cw, cd: weir and orifice coefficient
  Inflows of the network file (roofs, foul water) go straight into the nodes

Exchange, for the nodes whose coordinates lie in a fluid cell of the grid (the others are pipes only):
  manholes   closed by a cover of 0.6 m and 60 kg unless the file says otherwise. The cover is thrown off when the head
             under it exceeds its weight, m/(1000 pi D^2/4) = 0.21 m, above the rim or the water on it, and stays off:
             water then flows both ways. The rim is the bed of SFLOW. No water is lost at the ground level of the file
  gullies    as the file: the smaller of the weir over the rim and the orifice, in both directions
  outfalls   discharge into their cell and take its water level (the sea, a river); a stage of the network file is not used
A manhole wider than the cells takes the cells whose centres lie in it.

Step (rank 0 holds the network, after the momentum step and the losses of hydro_sflow): the water of these cells above
A 244 is part of the implicit system of the pipes, the change comes back to the cells: what leaves takes its momentum
with it, what comes up has none. No limit on the time step, no cell and no manhole is overdrawn

Budget: down and up count as abstraction and sources in REEF3D-SFLOW-Hydro-Budget.dat; the network has its own in
REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Sewer-Budget.dat (R 90). REEF3D_SFLOW_Sewer/: the network as .vtk at the output
times of SFLOW (P 181, P 182), the peaks of the nodes in REEF3D-SFLOW-Sewer-Nodes.dat
Not with mesh refinement, multi-block grids and the device (N 60: HYDRO is not on the device)
--------------------------------------------------------------------*/

class hydro_sflow_sewer : public increment
{
public:
    void ini(lexer*, fdm2D*, ghostcell*);

    // the exchange of the step, after the losses of hydro_sflow: b->WL, eta, UH, VH, WH and L (the losses of the step [m]);
    // up, down: its volumes [m3] over all ranks
    void step(lexer*, fdm2D*, ghostcell*, slice &L, double &up, double &down);
    void output(lexer*, bool due);                      // rank 0

    // checkpoints: the state of rank 0 on every rank (collective)
    void ckpt_state(ghostcell*, std::vector<double>&);
    bool ckpt_restore(const std::vector<double>&);

private:
    struct cell
    {
        int s, i, j;                                    // surface node of the coupling, cell of this rank
        double A;
    };

    void stop(lexer*, ghostcell*, const std::string&) const;
    int surface_node(lexer*, ghostcell*, double x, double y, double R);     // world coordinates, -1: not in the grid
    void read_inlets(lexer*, ghostcell*);
    void print_vtk(lexer*);
    void print_nodes(lexer*) const;

    hydro_sewer net;
    std::vector<int> surf;                              // node of the network of every surface node
    std::vector<cell> cells;
    std::vector<double> buf, dV, avail;

    struct inlet
    {
        double x, y, L, A, blocked;
        int node;
    };
    struct cover
    {
        double D = 0.6, m = 60.0, cw = 0.54, cd = 0.6;
    };
    std::vector<inlet> inlets;
    std::vector<cover> covers;                          // per node

    double Vdown = 0.0, Vup = 0.0;                      // cumulative [m3]
    double tvtk = 0.0;
    int nvtk = 0;
    std::ofstream bout;
};

#endif
