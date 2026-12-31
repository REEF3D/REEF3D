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

#include "nhflow_rankprof.h"
#include "ghostcell.h"
#include "lexer.h"
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <mpi.h>
#include <vector>

namespace nhflow_rankprof {
double t[N] = {0.0};
long cols = 0, cells = 0, ev_cells = -1;

namespace {
double tstep = 0.0, twave = 0.0;
int steps = 0;
}  // namespace

void reset()
{
    for(int k = 0; k < N; ++k)
        t[k] = 0.0;

    tstep = twave = 0.0;
    steps = 0;
}

void step_end(double steptime, double wavecalc)
{
    tstep += steptime;
    twave += wavecalc;
    ++steps;
}

// at the end of the run (all ranks): every rank's sums to rank 0, a table by rank in ms per step
void report(lexer *p, ghostcell *pgc, const char *model)
{
    // columns of the gathered row
    enum { c_cols = N,
           c_cells,
           c_evc,
           c_wave,
           c_step,
           NA };

    double v[NA];
    for(int k = 0; k < N; ++k)
        v[k] = t[k];
    v[c_cols] = double(cols);
    v[c_cells] = double(cells);
    v[c_evc] = double(ev_cells < 0 ? cells : ev_cells);
    v[c_wave] = twave;
    v[c_step] = tstep;

    const int P = p->mpi_size;
    std::vector<double> all;
    if(p->mpirank == 0)
        all.resize(size_t(NA) * size_t(P));

    MPI_Gather(v, NA, MPI_DOUBLE, p->mpirank == 0 ? all.data() : nullptr, NA, MPI_DOUBLE, 0, pgc->mpi_comm);

    if(p->mpirank != 0 || steps == 0)
        return;

    const std::ios_base::fmtflags fl = std::cout.flags();
    const std::streamsize pr = std::cout.precision();

    const double ms = 1000.0 / double(steps);
    auto at = [&](int r, int k)
    { return all[size_t(r) * NA + size_t(k)]; };

    std::cout << std::endl
              << model << " wave generation by rank [ms/step, own work; " << steps << " steps]" << std::endl;
    std::cout << "rank" << std::setw(9) << "cols" << std::setw(10) << "cells" << std::setw(10) << "ev_cells" << std::setw(9) << "eta" << std::setw(9) << "uvw"
              << std::setw(9) << "theory" << std::setw(9) << "ns/cell" << std::setw(9) << "xchg" << std::setw(9) << "precalc" << std::setw(9) << "pc_wait"
              << std::setw(9) << "stage" << std::setw(9) << "relax" << std::setw(9) << "wavegen" << std::setw(9) << "step" << std::endl;

    double th_max = 0.0, th_sum = 0.0, wg_max = 0.0, st_sum = 0.0;
    int th_rank = 0, idle = 0;
    long ncol = 0, ncell = 0;

    for(int r = 0; r < P; ++r)
    {
        const double th = at(r, theory_eta) + at(r, theory_uvw);
        const double ce = at(r, c_cells);
        const double ev = at(r, c_evc);

        std::cout << std::setw(4) << r << std::setw(9) << long(at(r, c_cols)) << std::setw(10) << long(ce) << std::setw(10) << long(ev)
                  << std::fixed << std::setprecision(2)
                  << std::setw(9) << ms * at(r, theory_eta) << std::setw(9) << ms * at(r, theory_uvw) << std::setw(9) << ms * th
                  << std::setprecision(0) << std::setw(9) << (ev > 0.0 ? 1.0e9 * at(r, theory_uvw) / (ev * double(steps)) : 0.0)
                  << std::setprecision(2) << std::setw(9) << ms * at(r, exchange)
                  << std::setw(9) << ms * at(r, precalc) << std::setw(9) << ms * at(r, precalc_wait) << std::setw(9) << ms * at(r, stage)
                  << std::setw(9) << ms * at(r, relax) << std::setw(9) << ms * at(r, c_wave) << std::setw(9) << ms * at(r, c_step) << std::endl;

        if(th > th_max)
        {
            th_max = th;
            th_rank = r;
        }
        th_sum += th;
        wg_max = std::max(wg_max, at(r, c_wave));
        st_sum += at(r, c_step);
        ncol += long(at(r, c_cols));
        ncell += long(ce);

        if(ce == 0.0)
            ++idle;
    }

    const double st = st_sum / double(P);

    std::cout << std::setprecision(2)
              << "zone: " << ncol << " active columns, " << ncell << " active cells; " << idle << " of " << P << " ranks without zone cells" << std::endl
              << "wave theory (eta + u,v,w): slowest rank " << th_rank << " " << ms * th_max << " ms/step, mean " << ms * th_sum / double(P)
              << ", sum " << ms * th_sum << "; step (mean of the ranks) " << ms * st << " ms" << std::endl
              << "wave theory of the slowest rank: " << (st > 0.0 ? 100.0 * th_max / st : 0.0) << " % of the step"
              << " (spread evenly: " << (st > 0.0 ? 100.0 * th_sum / double(P) / st : 0.0) << " %); wave generation (all, slowest rank): "
              << (st > 0.0 ? 100.0 * wg_max / st : 0.0) << " %" << std::endl
              << std::endl;

    std::cout.precision(pr);
    std::cout.flags(fl);
}
}  // namespace nhflow_rankprof
