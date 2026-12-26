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

#ifndef GAGE_DISCHARGE_SECTION_H_
#define GAGE_DISCHARGE_SECTION_H_

#include"increment.h"
#include<fstream>
#include<functional>

class lexer;
class ghostcell;

using namespace std;

// discharge gauges of SFLOW and NHFLOW (P 167 x): the discharge [m3/s] through the grid faces closest to x over the whole
// width of the domain, positive in x. The gauge sums the face discharges of the continuity equation, not the velocities of
// the cells: between two gauges in steady flow the discharge is the same, over a weir or a step too. P 166 1: also on the
// terminal. Cartesian grid of one block without mesh refinement (others: a message and no gauges).

class gage_discharge_section : public increment
{
public:
    gage_discharge_section(lexer*, ghostcell*, const char *solver);
    virtual ~gage_discharge_section();

    // qface(i,j): discharge per metre width of the face i+1/2 [m2/s]
    void start(lexer*, ghostcell*, const function<double(int,int)> &qface);
    void flush_files() { qout.flush(); }

    // the grids with gauges
    static bool available(lexer*);

private:
    int *iloc;          // face iloc+1/2 of this rank, -1: none
    double *q;
    int num;
    ofstream qout;
};

#endif
