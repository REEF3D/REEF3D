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

#ifndef SIXDOF_OUTPUT_H_
#define SIXDOF_OUTPUT_H_

class lexer;

// The outputs of the floating bodies, mooring lines (X 310) and nets (X 320): at the times of the water, so that the files
// with the same number belong together (P 15 1).
//
// Returns how many outputs the water makes at the end of this step (two when an interval and a window, or two windows, fall
// on the same step), and moves the times of the next ones on.
//   surface   false: the volume (P 20, P 30, windows P 35); true: the surface (P 181, P 182, windows P 185)
//   start     the output at the start of the run
//   t         the time of the state that is printed: the end of the step. The bodies are printed within the step, before
//             the driver moves simtime on (simtime + dt)
//   next      the time of the next output with P 30, P 182
//   nextT, nextF   those of the windows P 35 and P 185
//
// Without P 20 and P 35 the water is not printed; the bodies every 10 steps then (the default P 20 -10), as before.
int sixdof_outputs_due(lexer*, bool surface, bool start, double t, double &next, double *nextT, double *nextF);

#endif
