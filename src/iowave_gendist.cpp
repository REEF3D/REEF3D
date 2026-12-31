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

#include "ghostcell.h"
#include "iowave.h"
#include "lexer.h"
#include "wave_lib.h"
#include <algorithm>
#include <cstdlib>
#include <iomanip>
#include <numeric>

// The relaxation-zone wave theory spread over the ranks. The generation zone lies in a few subdomains of
// the decomposition (the first ranks in x for a wave tank): those ranks evaluated the wave theory while the
// others waited at the next exchange. Here the generation-zone columns of all ranks (gen_i, gen_j: the
// points genzone4_build registered with the wave library) get an evaluator rank each, about equal shares
// of the weight (the caller's cost per column), and the evaluators register the columns they evaluate in
// place of their own (wave_cache_points; the users of the cached index are fnpf_precalc_relax and
// nhflow_precalc_relax, which then go through the spread).
//
// Bit for bit the results of the evaluation by the column's rank: the same positions (xgen, ygen sent as
// they are), the same functions, the same zone sources (B 524 at the column's position). Where the wave
// library shares state between points (wave_lib_zgroup: points with the same phases, the u, v, w tables in
// z), the points of such a group of a rank are one unit and stay whole on one evaluator, and the evaluator
// registers them with their rank (wave_lib::cache_tag), so that its groups are those of the ranks; it
// evaluates them in the ranks' order. Collective (every rank calls the precalc of its model).
void iowave::gdist_build(lexer *p, ghostcell *pgc, const std::vector<double> &weight, const std::function<void(int)> &probe)
{
    gdist = -1;

    const char *env = std::getenv("REEF3D_WAVEGEN_LOCAL");
    if(p->mpi_size < 2 || (env != nullptr && env[0] == '1'))
        return;

    const char *force = std::getenv("REEF3D_WAVEGEN_SPREAD");
    const bool forced = force != nullptr && force[0] == '1';

    // wave data of the rank: HDC (B 92 61, the files of the rank), the coupled FNPF (B 92 62), the waves on
    // the background (B 530: the wave numbers on the rank's depth and current)
    if(p->B92 == 61 || p->B92 == 62 || p->B530 > 0)
        return;

    const int n = int(gen_i.size());

    // units: the points of a group of any source together (union-find over the groups of the sources)
    std::vector<int> par(n);
    std::iota(par.begin(), par.end(), 0);
    auto find = [&](int a)
    { while(par[a]!=a) { par[a] = par[par[a]]; a = par[a]; } return a; };

    const int ns = wave_nsources();
    std::vector<int> g;
    for(int s = 0; s < ns; ++s)
    {
        int id, type;
        double rot;
        wave_lib *lib = wave_source_lib(s, id, type, rot);
        if(lib == nullptr)
            continue;

        lib->wave_cache_groups(g);
        if(int(g.size()) != n)
            continue;

        std::vector<int> first(n > 0 ? size_t(*std::max_element(g.begin(), g.end())) + 1 : 0, -1);
        for(int q = 0; q < n; ++q)
        {
            if(first[g[q]] < 0)
                first[g[q]] = q;
            else
            {
                const int a = find(q), b = find(first[g[q]]);
                if(a != b)
                    par[std::max(a, b)] = std::min(a, b);
            }
        }
    }

    std::vector<int> unit(n);
    for(int q = 0; q < n; ++q)
        unit[q] = find(q);

    if(!gsp.build(pgc->mpi_comm, unit, weight))
        return;

    // worth it? (REEF3D_WAVEGEN_SPREAD=1: spread whatever the measurement)
    if(!forced && !gdist_worth(p, pgc, weight, probe))
    {
        // the measurement asked the library at the rank's own points: register them again as genzone4_build
        // did, so that the library's state is as if nothing had been asked
        std::vector<double> xg_(n), yg_(n);
        for(int q = 0; q < n; ++q)
        {
            i = gen_i[q];
            j = gen_j[q];
            xg_[q] = xgen(p);
            yg_[q] = ygen(p);
        }
        wave_cache_points(p, pgc, xg_, yg_);
        return;
    }

    // the positions to the evaluators: generation coordinates (the cache) and the position (the zone's sources)
    const int P = p->mpi_size;
    gd_sbuf.clear();
    gd_scnt.assign(P, 0);
    size_t m = 0;
    for(int e = 0; e < P; ++e)
        for(int c = 0; c < gsp.send_cnt[e]; ++c, ++m)
        {
            i = gen_i[gsp.send[m]];
            j = gen_j[gsp.send[m]];
            gd_sbuf.push_back(xgen(p));
            gd_sbuf.push_back(ygen(p));
            gd_sbuf.push_back(p->pos_x());
            gd_sbuf.push_back(p->pos_y());
            gd_scnt[e] += 4;
        }

    gsp.exchange(gd_sbuf, gd_scnt, gd_rbuf, gd_rcnt);

    const int nev = int(gsp.ev_owner.size());
    std::vector<double> xg(nev), yg(nev);
    gd_src.assign(nev, nullptr);
    for(int k = 0; k < nev; ++k)
    {
        xg[k] = gd_rbuf[4 * k];
        yg[k] = gd_rbuf[4 * k + 1];
        const bc_zone *z = zones.relax_zone_at(gd_rbuf[4 * k + 2], gd_rbuf[4 * k + 3]);
        gd_src[k] = (z != nullptr && !z->sources.empty()) ? &z->sources : nullptr;
    }

    // the evaluator's points in place of its own, with their ranks (the groups of the ranks)
    gd_tag = gsp.ev_owner;
    for(int s = 0; s < ns; ++s)
    {
        int id, type;
        double rot;
        wave_lib *lib = wave_source_lib(s, id, type, rot);
        if(lib != nullptr)
            lib->cache_tag = &gd_tag;
    }

    wave_cache_points(p, pgc, xg, yg);

    for(int s = 0; s < ns; ++s)
    {
        int id, type;
        double rot;
        wave_lib *lib = wave_source_lib(s, id, type, rot);
        if(lib != nullptr)
            lib->cache_tag = nullptr;
    }

    gd_off.assign(n, 0);
    gdist = 1;

    if(p->mpirank == 0)
        cout << "wave generation (B 98 2): the wave theory at the " << gsp.npoints << " generation-zone columns spread over the " << P
             << " ranks (" << gsp.nunits << " units, largest share " << setprecision(3) << (gsp.wmean > 0.0 ? gsp.wmax / gsp.wmean : 0.0)
             << " x the mean" << (forced ? "; REEF3D_WAVEGEN_SPREAD=1" : "") << "; REEF3D_WAVEGEN_LOCAL=1: each rank its own columns)" << endl;
}

// Is the spread worth its exchange? Measured once, at the build (collective):
// - the rank's wave theory per call: the caller's probe on a sample of its columns (at most 64, evenly over
//   them), scaled by the weights to all of them;
// - the exchange per call: three rounds there and back with 4 values per unit of weight (NHFLOW, weight
//   1 + m: 2 + m there and 1 + 3 m back; FNPF, weight 1: 1 and 2), the fastest; the slowest rank.
// Local, a call takes the slowest rank's theory T_max. Spread, the mean T_sum / P times the largest share
// (wmax / wmean), plus the exchange t_x. Spread when it saves more than t_x again (a margin for what the
// estimate leaves out: the synchronisation of every rank at the exchange, the packing). The same decision
// on all ranks (from reduced values). The results are bitwise the same either way.
bool iowave::gdist_worth(lexer *p, ghostcell *pgc, const std::vector<double> &weight, const std::function<void(int)> &probe)
{
    const int n = int(weight.size());
    const int P = p->mpi_size;

    // the theory of this rank
    double tr = 0.0;
    if(n > 0 && probe)
    {
        const int ns = std::min(n, 64);
        double ws = 0.0, wt = 0.0;
        for(int q = 0; q < n; ++q)
            wt += weight[q];

        const double t0 = pgc->timer();
        for(int s = 0; s < ns; ++s)
        {
            const int q = int((long(s) * long(n)) / long(ns));
            probe(q);
            ws += weight[q];
        }
        const double t1 = pgc->timer();

        if(ws > 0.0)
            tr = (t1 - t0) * wt / ws;
    }

    double tmax = 0.0, tsum = 0.0;
    MPI_Allreduce(&tr, &tmax, 1, MPI_DOUBLE, MPI_MAX, pgc->mpi_comm);
    MPI_Allreduce(&tr, &tsum, 1, MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);

    // the exchange
    std::vector<double> sb, rb, bb, back;
    std::vector<int> sc(P, 0), rc, bc, brc;
    size_t m = 0;
    for(int e = 0; e < P; ++e)
        for(int c = 0; c < gsp.send_cnt[e]; ++c, ++m)
        {
            const int nv = std::max(1, int(4.0 * weight[gsp.send[m]] + 0.5));
            sb.insert(sb.end(), size_t(nv), 1.0);
            sc[e] += nv;
        }

    double tx = 1.0e20;
    for(int rep = 0; rep < 3; ++rep)
    {
        MPI_Barrier(pgc->mpi_comm);
        const double t0 = pgc->timer();
        gsp.exchange(sb, sc, rb, rc);
        bc = rc;
        bb.assign(rb.size(), 2.0);
        gsp.exchange(bb, bc, back, brc);
        tx = std::min(tx, pgc->timer() - t0);
    }
    double txm = 0.0;
    MPI_Allreduce(&tx, &txm, 1, MPI_DOUBLE, MPI_MAX, pgc->mpi_comm);

    const double share = gsp.wmean > 0.0 ? gsp.wmax / gsp.wmean : 1.0;
    const double tspread = tsum / double(P) * share + txm;
    const bool worth = tmax - tspread > txm;

    if(p->mpirank == 0)
        cout << "wave generation (B 98 2): per call " << setprecision(3) << 1000.0 * tmax << " ms on the slowest rank, spread "
             << 1000.0 * tsum / double(P) * share << " ms + exchange " << 1000.0 * txm << " ms: "
             << (worth ? "spread" : "each rank its own columns (the gain below the exchange time; REEF3D_WAVEGEN_SPREAD=1: spread)") << endl;

    return worth;
}
