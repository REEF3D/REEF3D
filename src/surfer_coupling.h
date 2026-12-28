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

#ifndef SURFER_COUPLING_H_
#define SURFER_COUPLING_H_

#include"increment.h"
#include"surfer_brain.h"
#include<string>
#include<vector>
#include<memory>

class lexer;
class fdm_nhf;
class ghostcell;

using namespace std;

// Surfers on the waves of NHFLOW (Z 60 1, surfer.dat): one-way, the water does not feel them. The free surface, the
// velocity at the surface and the broken water of a window go to every rank once per step, the surfers are shared out
// over the ranks. From all rides follows how surfable the break is, for each skill (rating).

class surfer_coupling : public increment
{
public:
    surfer_coupling(lexer*, ghostcell*);
    virtual ~surfer_coupling();

    void start_nhflow(lexer*, fdm_nhf*, ghostcell*);     // after the flow step: the surfers over the step

private:
    struct surfer
    {
        surfer_brain b;
        int owner = 0;
        bool single = true;                              // a surfer of its own (log and figure), else of a line-up
        size_t sent = 0;                                 // rides already reported
    };
    struct onset {double t, x, y, H, c, nx, ny, slope, depth;};
    static const int NS = 18;                            // state of a surfer to rank 0
    static const int NR = 21;                            // a ride

    void read(lexer*, ghostcell*);
    void ini(lexer*, fdm_nhf*, ghostcell*);
    void gather(lexer*, fdm_nhf*, ghostcell*, double t);
    void breakline(double t);
    void rides(lexer*, ghostcell*);
    void states(lexer*, ghostcell*, double t);
    void print_figures(lexer*, double t);
    void rating(double t);
    void record(double t);

    surfer_wave W;
    std::vector<std::unique_ptr<surfer>> S;
    std::vector<double> all;                             // rides of all surfers on rank 0, NR each
    std::vector<double> st;
    std::vector<onset> brk;                              // where the waves start to break
    std::vector<double> tlast, xlast;                    // per row: the last time with broken water, its outer edge then

    double wx0 = 1.0, wx1 = -1.0, wy0 = 1.0, wy1 = -1.0; // window
    double tstart = 0.0, hmin = 0.5, doutside = 0.0;
    double dtlog = 0.05, dtprint = 0.1, dtrec = 0.0;
    double tlog = -1.0e20, tprint = -1.0e20, trec = -1.0e20, trate = 0.0;
    int count = 0, nrec = 0;
    bool started = false;
    std::vector<float> buf;
    std::string outdir = "./REEF3D_NHFLOW_Surfer";
};

#endif
