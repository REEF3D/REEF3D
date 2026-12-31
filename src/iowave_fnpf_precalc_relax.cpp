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

#include "ghostcell.h"
#include "iowave.h"
#include "lexer.h"

void iowave::fnpf_precalc_relax(lexer *p, ghostcell *pgc)
{
    p->wavetime = p->simtime + p->RK_alpha * p->dt;

    if(!gen_built)
    {
        genzone4_build(p, pgc);
        gdist = 0;
    }

    // the cost of a column: eta and Fifsf; the probe: as below for column q
    if(gdist == 0)
    {
        const bool zs = zones.has_sources();
        gdist_build(p, pgc, std::vector<double>(gen_i.size(), 1.0), [&](int q)
                    {
            i = gen_i[q];
            j = gen_j[q];

            if(zs)
            select_sources(gen_src[q]);

            PSLICECHECK4
            {
            const double e = wave_eta_c(p,pgc,q);
            if(f_switch==1)
            wave_fi_c(p,pgc,q,e);
            }

            if(zs)
            select_sources(nullptr); });
    }

    // the evaluation spread over the ranks
    if(gdist == 1)
    {
        fnpf_precalc_relax_dist(p, pgc);
        return;
    }

    const bool zsel = zones.has_sources();

    // eta and Fifsf of a cell together, so the cell's cached phases are read
    // once (they do not fit in cache for many components). Fifsf is evaluated
    // at the surface eta(i,j) just computed, which the halo exchange below
    // does not change at interior cells; the Fifsfval count sequence is that
    // of the relaxation functions (SLICELOOP4 order).
    count = 0;

    if(relax_gen)
        for(size_t q = 0; q < gen_i.size(); ++q)
        {
            i = gen_i[q];
            j = gen_j[q];

            if(zsel)
                select_sources(gen_src[q]);

            PSLICECHECK4
            {
                eta(i, j) = wave_eta_c(p, pgc, int(q));

                if(f_switch == 1)
                {
                    Fifsfval[count] = wave_fi_c(p, pgc, int(q), eta(i, j));
                    ++count;
                }
            }
        }

    if(zsel)
        select_sources(nullptr);

    pgc->gcsl_start4(p, eta, 50);
}

// the evaluation spread over the ranks (iowave_gendist.cpp): each rank sends which of its generation-zone
// columns are active (PSLICECHECK4), the evaluators compute eta and Fifsf at that eta for them (as
// fnpf_precalc_relax), the values go back to the columns' ranks, which fill eta and Fifsfval in the
// order of fnpf_precalc_relax
void iowave::fnpf_precalc_relax_dist(lexer *p, ghostcell *pgc)
{
    const int P = p->mpi_size;
    const bool zsel = zones.has_sources();

    // active columns: one value per column, in the order of the spread
    gd_sbuf.clear();
    gd_scnt.assign(P, 0);
    size_t m = 0;
    for(int e = 0; e < P; ++e)
        for(int c = 0; c < gsp.send_cnt[e]; ++c, ++m)
        {
            i = gen_i[gsp.send[m]];
            j = gen_j[gsp.send[m]];
            gd_sbuf.push_back(p->flagslice4[IJ] > 0 ? 1.0 : 0.0);
            ++gd_scnt[e];
        }

    gsp.exchange(gd_sbuf, gd_scnt, gd_rbuf, gd_rcnt);

    // my share: eta, then Fifsf at that eta
    const int nev = int(gd_src.size());
    std::vector<double> val(2 * size_t(nev), 0.0);
    for(int k = 0; k < nev; ++k)
    {
        if(zsel)
            select_sources(gd_src[k]);

        if(gd_rbuf[k] > 0.5)
        {
            const double e = wave_eta_c(p, pgc, k);
            val[2 * k] = e;
            val[2 * k + 1] = (f_switch == 1) ? wave_fi_c(p, pgc, k, e) : 0.0;
        }
    }

    if(zsel)
        select_sources(nullptr);

    // back to the columns' ranks: two values per column
    std::vector<int> cnt(P);
    for(int r = 0; r < P; ++r)
        cnt[r] = 2 * gd_rcnt[r];

    gsp.exchange(val, cnt, gd_rbuf, gd_rcnt);

    // in the order of fnpf_precalc_relax (the active zone columns, Fifsfval counted along)
    count = 0;
    for(size_t q = 0; q < gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        PSLICECHECK4
        {
            eta(i, j) = gd_rbuf[2 * size_t(gsp.pos[q])];

            if(f_switch == 1)
            {
                Fifsfval[count] = gd_rbuf[2 * size_t(gsp.pos[q]) + 1];
                ++count;
            }
        }
    }

    pgc->gcsl_start4(p, eta, 50);
}
