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

#ifndef OUTFLOW_LEVEL_H_
#define OUTFLOW_LEVEL_H_

#include"lexer.h"

//  F 64: the water level at the outflow goes from F 60 to its value (F 62) over the first F 64 seconds of the run, along
//  a cosine, in every solver the same (CFD, NHFLOW, SFLOW and the blocks of a multi-block grid). t: the simulation time,
//  that of the start of the step (p->simtime within a step); I 50: the time at the start of the run. A restart
//  goes on where the run was. F 64 0 or without F 60: the level at once

inline double outflow_level(const lexer *p, double level, double t)
{
    if(!(p->F64>0.0) || p->F60<=-1.0e19)
    return level;

    const double s = (t - p->I50)/p->F64;

    if(s>=1.0)
    return level;

    const double f = s>0.0 ? 0.5*cos(PI + PI*s) + 0.5 : 0.0;

    return f*level + (1.0-f)*p->F60;
}

inline double outflow_level(const lexer *p, double level) { return outflow_level(p,level,p->simtime); }

#endif
