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

#ifndef HYDRO_SFLOW_SEWER_H_
#define HYDRO_SFLOW_SEWER_H_

#include"hydro_sewer.h"
#include"increment.h"
#include<array>
#include<fstream>
#include<string>
#include<utility>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;
class slice;
class hydro_sflow_leaves;
class sflow_device;

/*--------------------------------------------------------------------
REEF3D::HYDRO: the sewer network (hydro_sewer) coupled with SFLOW, R 120 1

Input files in the case folder:
  hydro_sewer.inp           the network, SWMM format (hydro_sewer_inp.cpp), COORDINATES in world coordinates
  hydro_sewer_inlets.dat    optional, one line per gully or manhole cover (# comment):
      inlet  x y  node  L A  [blocked]   gully at (x,y), into a node or * (the nearest manhole): length of the rim that
                                         water can flow over L [m], open area A [m2], blocked fraction 0..1
                                         for the whole run
      grate  plate  keep  [least]        the gullies in the lines after it: area of the grate with its bars [m2] (0, default:
                                         twice the open area), share of the arriving leaves that stays on it (0.7), share of
                                         the openings that leaves never shut (0; a kerb opening, a leaky mat of leaves)
      leaves  c                          leaves on the ground, c [m2 leaf/m2 ground], or an ESRI grid of it (file.asc)
      lift  u h                          the leaves move where the water is faster than u and deeper than h (0.05 m/s, 0.005 m)
      tree  x y  R c                     more leaves within R [m] of a tree
      cover  node  D  m  [cw cd]         manhole with a cover of diameter D [m] and mass m [kg], 0: open.
                                         cw, cd: weir and orifice coefficient
      river  node  cell  [share]         with the catchment model (R 100 2): the discharge of hydrology cell <cell> of
                                         hydro_grid.dat, or this share of it (1), goes into the node instead of the next cell or
                                         the grid: a river into the reach, lake or strait the network stands for, the runoff of
                                         a district into its manholes. The shares of a cell add up to 1
  Inflows of the network file (roofs, foul water) go straight into the nodes

Exchange, for the nodes whose coordinates lie in a fluid cell of the grid (the others are pipes only):
  manholes   closed by a cover of 0.6 m and 60 kg unless the file says otherwise. The cover is thrown off when the head
             under it exceeds its weight, m/(1000 pi D^2/4) = 0.21 m, above the rim or the water on it, and stays off:
             water then flows both ways. The rim is the bed of SFLOW. No water is lost at the ground level of the file
  gullies    as the file: the smaller of the weir over the rim and the orifice, in both directions
  outfalls   discharge into their cell and take its water level (the sea, a river); a stage of the network file is not used
             an open channel (a river, a strait) into the cells within its width of the point
Leaves (hydro_sflow_leaves.h, with a line leaves or tree) move with the water of SFLOW. At a gully the share of the leaves
of its cell goes down that the water has that goes down; keep of it stays on the grate, the rest goes into the pipes. The
leaf area on a grate, a, leaves the share exp(-a/plate) of its rim and openings free (with least: least + (1-least) exp): leaves fall at random and cover each
other. Water that comes up washes the grate clean. What this rests on:
  keep 0.7   Burgi & Gober (1977), FHWA-RD-77-24: 150 paper leaves of 76 x 102 mm on eight full-size grates, after 15 min
             9 to 61 % (mean 31 %) had passed or were washed off: less for wide bars (0.4 to 0.6), more for narrow ones (0.9)
  free share the loss of discharge about as the blocked area: Hao et al. (2021), Water 13, 826: 17 % at 25 % blocked, 45 % at
             50 %; Gomez et al. (2018), J. Flood Risk Manag. 12, e12479: 0.23 to 0.50 for 10 to 50 % blocked
  assumed    leaves at random and watertight, no self-cleaning. No experiment was found that measured the discharge of a gully
             while leaves collect on it: with least = 0 the result is on the severe side, plate and least are to be calibrated
A manhole wider than the cells takes the cells whose centres lie in it.

Step (rank 0 holds the network, after the momentum step and the losses of hydro_sflow): the water of these cells above
A 244 is part of the implicit system of the pipes, the change comes back to the cells: what leaves takes its momentum
with it, what comes up has none. No limit on the time step, no cell and no manhole is overdrawn

Subgrid bathymetry (A 237 1): the network sees the level of the cell and its area under water, the rims lie on the mean bed
of that area

Budget: down and up count as abstraction and sources in REEF3D-SFLOW-Hydro-Budget.dat; the network has its own in
REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Sewer-Budget.dat (R 90). REEF3D_SFLOW_Sewer/: the network as .vtk at the output
times of SFLOW (P 181, P 182), the peaks of the nodes and the water that came up there in REEF3D-SFLOW-Sewer-Nodes.dat, the
peak discharge of the pipes against that of the full pipe and how long they were full in REEF3D-SFLOW-Sewer-Links.dat, the
water and the leaves of every gully in REEF3D-SFLOW-Sewer-Inlets.dat. The leaf area: REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Leaves.dat (R 90), its cover in
the .vtp files (leaves)
Multi-block grids (G 50 1): the nodes lie in the cells of any block
Not with mesh refinement; leaves only on one Cartesian grid, not with the device (N 60)
--------------------------------------------------------------------*/

class hydro_sflow_sewer : public increment
{
public:
    ~hydro_sflow_sewer();
    void ini(lexer*, fdm2D*, ghostcell*, const std::vector<std::pair<lexer*,fdm2D*>>&);     // the grids of this rank

    // the exchange of the step, after the losses of hydro_sflow: WL, eta, UH, VH, WH and hydro_sflow::L (the losses of the
    // step [m]) of the grids; up, down: its volumes [m3] over all ranks
    void step(lexer*, fdm2D*, ghostcell*, double &up, double &down);

    // ... with SFLOW on a device (N 60, one grid, one rank): the cells of the network from it before the step, their
    // changes to it after it (hydro_sflow::device_exchange)
    void device_step(lexer*, fdm2D*, ghostcell*, sflow_device*, double &up, double &down);
    int exchange_cells() const {return (int)cells.size();}

    // the catchment model (R 100 2): cells whose discharge goes into the network, their discharge times f from now on [m3/s]
    bool takes(int cell) const;
    int river_cell_max() const;
    int openings() const {return nopen;}                // manholes and gullies in the grid
    void rivers(const std::vector<double> &Q, double f);
    std::array<double,5> volumes(ghostcell*) const;     // stored, own inflow, outflow, spill, net to the cells [m3], all ranks
    void output(lexer*, bool due);                      // rank 0

    // checkpoints: the state of rank 0 on every rank (collective)
    void ckpt_state(ghostcell*, std::vector<double>&);
    bool ckpt_restore(const std::vector<double>&);

    hydro_sflow_leaves *leaves = nullptr;

private:
    struct cell
    {
        int s, g, i, j;                                 // surface node of the coupling, grid and cell of this rank
        double A;
    };

    void stop(lexer*, ghostcell*, const std::string&) const;
    int surface_node(lexer*, ghostcell*, double x, double y, double R);     // world coordinates, -1: not in the grid
    void read_inlets(lexer*, ghostcell*);
    void leaves_down(int ns);
    void print_vtk(lexer*);
    void print_nodes(lexer*) const;
    void print_inlets(lexer*) const;
    void print_links(lexer*) const;

    std::vector<std::pair<lexer*,fdm2D*>> gr;
    hydro_sewer net;
    std::vector<int> surf;                              // node of the network of every surface node
    std::vector<cell> cells;
    std::vector<double> buf, dV, avail, area;

    struct inlet
    {
        double x, y, L, A, blocked, plate, keep, least;
        int node;
    };
    struct cover
    {
        double D = 0.6, m = 60.0, cw = 0.54, cd = 0.6;
    };
    struct river
    {
        int node, cell;
        double share;
    };
    std::vector<river> riv;
    int nopen = 0;
    double Vriver = 0.0;                                // cumulative [m3], in net.Vin
    std::vector<inlet> inlets;
    std::vector<cover> covers;                          // per node

    // gullies in the grid: their links, cumulative water that went down [m3]
    std::vector<int> gully;
    std::vector<double> Vin, gully_x, gully_y;

    struct tree {double x, y, R, c;};
    std::vector<tree> trees;
    double cover0 = 0.0, ulift = 0.05, hlift = 0.005;
    std::string cover_file;
    std::vector<char> drawn;                            // surface nodes whose water went down in the last step
    double Lground = 0.0, Lmoving = 0.0, Lout = 0.0, Lstart = 0.0;     // leaf area [m2]

    double Vdown = 0.0, Vup = 0.0;                      // cumulative [m3]
    double tvtk = 0.0;
    int nvtk = 0;
    std::ofstream bout,lout;
};

#endif
