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

#ifndef HYDRO_COUPLE_H_
#define HYDRO_COUPLE_H_

#include"increment.h"
#include<fstream>
#include<string>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;
class hydro_core;

using namespace std;

/*
REEF3D::HYDRO M3: the catchment model (hydro_core) coupled with SFLOW in one run (R 100 2, A 10 2)

Overlap (built at the start from the cells of both grids, no file): every SFLOW cell belongs to the hydrology
cell its centre lies in (world coordinates, Xout/Yout); A_ov(h) is the SFLOW area of hydrology cell h.

Every hydrology step dt_h (R 101), at the SFLOW time t_s (catchment time t0 + t_s - W):
 1. SFLOW -> HYDRO, the volumes of the last interval:
      the outflow over the open boundary faces of every SFLOW cell (semi-implicit: hydro_sflow::Bq) returns
      into the first hydrology cell at or below the cell that holds the SFLOW cell whose flow path does not
      enter SFLOW (none: it leaves the catchment); explicit SFLOW: the total outflow into the cell below the
      most downstream entering cell
      the infiltration of SFLOW (R 30) on the SFLOW cells of hydrology cell h into the upper zone of h
 2. the catchment model steps from t to t + dt_h (hydro_core::step)
 3. HYDRO -> SFLOW for the interval, as source rates C of hydro_sflow (hydro_sflow::C):
      the share s = min(1, A_ov/A) of the runoff of every cell, spread evenly over its SFLOW cells,
      the discharge of every cell whose fine flow path (hydro_grid.dat version 2) enters SFLOW, at the
      first point of the path in a fluid SFLOW cell (the cell is not passed downstream)
 4. the SFLOW steps end on t + dt_h (the rest of the interval in equal steps no longer than the step of the time
    step control), so that SFLOW takes exactly the volumes HYDRO gives.

River start state (R 109 W > 0, with the hot start R 108 1): the channels of the catchment model are set to the
steady discharges of the coupled network for the runoff of the state (cells under SFLOW no longer carry the river
that SFLOW carries now; the change of their volume is reported), and SFLOW runs W seconds with these sources
held (raised over the first half with a cosine ramp: a step into the dry channels sets off surges), its outflow
leaving. The coupled budget and the exchanges start at t_s = W from the catchment state.

Budget of both models REEF3D_HYDRO/REEF3D-HYDRO-Coupled.dat at every exchange, cumulative since its start [m3]:
precipitation, glacier melt, evaporation (HYDRO), outflow of the catchment, SFLOW rain, sources of R 40,
boundary inflow, evaporation, abstraction, infiltration outside the hydrology cells, outflow that leaves,
the storage of both models with the return volumes of the last interval, residual.

Checkpoints (P 48, I 45): the catchment model, the coupling and the fields C, Bq, Fp of hydro_sflow.

Multi-block grids of SFLOW (G 50 1): the overlap, the entry points and the returns over the cells of all blocks, the
river paths enter the block that holds them. With the pipe network (R 120 1) the discharge of a cell can go into a node of
it (line river in hydro_sewer_inlets.dat): a river reach, a strait or a sewer between the catchment and the grid.

Not yet: mesh refinement of SFLOW, NHFLOW (M6).
*/

class hydro_couple : public increment
{
public:
    hydro_couple(lexer*, fdm2D*, ghostcell*);
    ~hydro_couple();

    void ini(lexer*, fdm2D*, ghostcell*, const vector<pair<lexer*,fdm2D*>>&);   // the grids of this rank, the native one first
    void step(lexer*, fdm2D*, ghostcell*);      // the start of an SFLOW step
    bool due(lexer*) const;                     // an exchange at the start of this step
    void final(lexer*, fdm2D*, ghostcell*);     // the end of the run

    void ckpt_state(lexer*, ghostcell*, vector<double>&);       // collective, rank 0's blob
    bool ckpt_restore(lexer*, fdm2D*, const vector<double>&);
    void flush();

private:
    void stop(lexer*, ghostcell*, const string&) const;
    void exchange_in(lexer*, fdm2D*, ghostcell*);
    void sources(lexer*, fdm2D*, ghostcell*, const vector<double> &qs, const vector<double> &qe);
    void start_state(lexer*, fdm2D*, ghostcell*);
    void start_budget(lexer*, fdm2D*, ghostcell*);
    void budget(lexer*, fdm2D*, ghostcell*);
    template<class F> void cells(F);
    double xw(lexer*, int, int) const;
    double yw(lexer*, int, int) const;

    hydro_core *hc;
    vector<pair<lexer*,fdm2D*>> gr;
    double t0, tnext, warm;
    vector<int> hcell;              // hydrology cell of every SFLOW cell (SLICELOOP4 order), -1 none
    vector<int> rcell;              // return cell of the outflow of every SFLOW cell (SLICELOOP4 order), -1 out
    vector<double> aov;             // SFLOW area of every hydrology cell [m2]
    vector<double> Cw;              // river start state: the steady source rates (SLICELOOP4 order), ramped in
    double qw;
    vector<double> qwn;             // and the steady discharges into the pipe network
    struct entry {int n, g, ci, cj; double area;};
    vector<entry> ent;              // entry points in cells of this rank
    int ret;                        // explicit SFLOW: the cell of the total outflow
    double Vqo0, Vleave, Vinfout, S0, Vadj, Vwarm;
    double b0[6];                   // SFLOW volumes at the start of the coupled budget: rain, sources, coupled, inflow, evaporation, abstraction
    double n0[5];                   // pipe network at the start of the coupled budget
    int nexch;
    bool started, opened;
    ofstream fout;
};

#endif
