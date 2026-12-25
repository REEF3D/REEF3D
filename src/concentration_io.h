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

#ifndef CONCENTRATION_IO_H_
#define CONCENTRATION_IO_H_

#include"concentration.h"
#include"increment.h"
#include"field4.h"
#include"fluid_update.h"
#include<vector>

class lexer;
class fdm;
class ghostcell;

using namespace std;

class concentration_io : public concentration, increment
{
public:
    concentration_io(lexer*,fdm*);
	virtual ~concentration_io();

    void print_3D(lexer*, fdm*, ghostcell*, std::vector<char>&, size_t&) override final;
    void ini(lexer*, fdm*, ghostcell*, concentration *pconcentration) override final;
    double val(int,int,int) override final;

    void name_ParaView_parallel(lexer*, ofstream&) override final;
    void name_ParaView(lexer*, ostream&, int*, int &) override final;
    void offset_ParaView(lexer*, int*, int &) override final;

    field4 C;
	fluid_update *pupdate;

    // C 30 > 0: the oxygen taken by a school of fish, from fish_oxygen.dat ("x y z m", m the oxygen taken [kg/s]),
    // spread with the Peskin kernel of the nets as a sink of the concentration over C 30 (the saturation [kg/m3])
    // in the same file, "factor t f" lines: the sink times f(t), linear in the simulation time between them (feeding,
    // the day); "crit c": below the concentration c the sink falls in proportion to it (the fish take less)
    field4 S;
    int S_on;
    vector<double> S_t, S_f;
    double S_crit;
    // "time t" lines: the points after each make a sink of its own at the time t (in s, ascending), linear in the
    // simulation time between them and held beyond them (moving fish: the uptake of agents over a tide); the points
    // before the first "time" line stay at all times
    vector<double> Sb_t;
    vector<field4*> Sb;
    // the points of S (the first) and of each time block, 4 values each: a school in a cage of coral.txt moves with it
    // (fish_cage), the sinks are spread again when the cage has moved
    vector<vector<double>> Sp;
    long S_moves = -1;
    // without C 30: the concentration as a scent, its sources in scent_sources.dat (when the file is there): points
    // "x y z m" (m the scent released, concentration times m3/s), "factor", "time" as above, and "hold x0 x1 y0 y1 z0 z1 c":
    // in this box it is held at c (a tributary, the attraction flow of a fishway, the inflow)
    struct held {double b[6], c;};
    vector<held> S_hold;
    double source_factor(double);
    void source_boxes(lexer*, field &solid, field &C0, field &L, double f, double dt);
    void source_spread(lexer*, field4&, const vector<double>&);
    void source_ini(lexer*, ghostcell*);
    void add_source(lexer*, fdm*);
    // the same into L, with the concentration C0 at the start of the step and the time step dt: for the mesh refinement
    // (cfd_amr_scalar.cpp), on level 0 and, from the points, on a patch whose cells are r times finer than those of level 0
    void add_source(lexer*, field &solid, field &C0, field &L, double dt);
    void add_source_patch(lexer*, field &solid, field &C0, field &L, double dt, double t, double r);

    static field4 *scent;           // the concentration, for the noses of the fish (X 212)

private:

	float ffn;
	double ddn;
	int n,iin;
	
	double fx(double,double,double,double,double);
	double fz(double,double,double,double,double);
};

#endif

