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

#ifndef NHFLOW_RANKPROF_H_
#define NHFLOW_RANKPROF_H_

class lexer;
class ghostcell;

// NHFLOW (and SFLOW) wave generation by rank: the own work of every rank in the parts of the wave generation, summed over
// the steps of the main loop, and the number of generation-zone columns and cells of the rank. report() prints a
// table by rank at the end of the run (MPI_Gather to rank 0): where the zone lies in a few subdomains, those
// ranks evaluate the wave theory while the others wait, and the global maximum (wavegentime) does not say which.
namespace nhflow_rankprof
{
    enum id
    {
        theory_eta,     // nhflow_precalc_relax: eta at the active zone columns
        theory_uvw,     // nhflow_precalc_relax: u, v, w at the active zone cells
        precalc,        // wavegen_precalc_nhflow, own work (before its gcsync)
        precalc_wait,   // the wait for the other ranks: NHFLOW the gcsync at the end of wavegen_precalc_nhflow,
                        // SFLOW the halo exchange of eta in wavegen_2D_precalc
        stage,          // wavegen_stage_nhflow (SI with B 95), own work
        relax,          // WL/U/V/W/P/turbulence relaxation
        exchange,       // the wave generation spread over the ranks: packing, the exchanges, filling the values
        N
    };

    extern double t[N];
    extern long cols, cells;    // active zone columns and cells of the rank (last call of nhflow_precalc_relax)
    extern long ev_cells;       // cells whose u, v, w the rank evaluated (last call; spread: for other ranks too)

    void reset();
    void step_end(double steptime, double wavecalc);
    void report(lexer*, ghostcell*, const char *model="NHFLOW");
}

#endif
