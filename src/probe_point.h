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

#ifndef PROBE_POINT_H_
#define PROBE_POINT_H_

#include"boundarycheck.h"
#include<iostream>
#include<fstream>
#include<vector>

class lexer;
class fdm;
class ghostcell;
class field;
class turbulence;
class amr_grid_lookup;

using namespace std;

class probe_point : public boundarycheck
{
public:
    probe_point(lexer*,fdm*,ghostcell*);
	virtual ~probe_point();

	void start(lexer*, fdm*, ghostcell*,turbulence*);

    const amr_grid_lookup *amr = nullptr;     // CFD mesh refinement: the finest grid at the probe

    // the row before, with the positions of the probes, in the state of the printer (checkpoint); on a
    // restart from q on, not taken where the probes are others
    void ckpt_state(std::vector<double>&) const;
    void ckpt_restore(const std::vector<double>&, size_t q);


private:
    void ini_location(lexer*, fdm*, ghostcell*);
	char name[100];

    int *iloc,*jloc,*kloc,*flag;
    int n;
	const int probenum;
    ofstream *pout;

    // the row before (its time and values, behind them 1 when there is one): the velocities and the
    // turbulence at the time of the pressure are linear between it and the new one (cfd_press_time.h)
    std::vector<double> last, pos;     // pos: x, y, z of the probes
	

};

#endif
