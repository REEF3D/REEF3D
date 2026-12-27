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

#ifndef FISH_FORCING_H_
#define FISH_FORCING_H_

#include"momentum_sink.h"
#include<vector>
#include<fstream>

class lexer;
class ghostcell;

// X 340 1: the forces of a school of fish on the water, as point forces from fish_forces.dat (the agent fish of
// tools/fish_agents, fish_agents3d.py --forces), spread onto the grid of CFD or NHFLOW (momentum_sink).  The file: lines "x y z fx fy fz" (the force of the
// fish on the water [N]), in blocks that each start with a line "t <time>" (without one, a single block from t
// = 0); at each time the last block that has begun acts.  Lines that start with "#" are comments.  With the
// 6DOF of no floating body (sixdof_void). The points of a school in a cage of coral.txt (keyword fish) move with it.
class fish_forcing
{
public:
    fish_forcing(lexer*, ghostcell*);

    // the forces at the time of the step
    void update(lexer*);

private:
    struct block
    {
        double t;
        std::vector<double> x, f;       // 3 per point
    };
    std::vector<block> blocks;
    int current;
    long moves = -1;
    momentum_sink sink;
    std::ofstream logout;
};

#endif
