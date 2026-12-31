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

#include "wavegen_spread.h"
#include <algorithm>
#include <map>

bool wavegen_spread::build(MPI_Comm comm_, const std::vector<int> &unit, const std::vector<double> &weight)
{
    comm = comm_;
    MPI_Comm_size(comm, &P);
    int me = 0;
    MPI_Comm_rank(comm, &me);

    const int n = int(unit.size());

    // my units in the order of their first point, their weights
    std::map<int, int> uid;
    std::vector<int> uof(n);
    std::vector<double> uw;
    for(int q = 0; q < n; ++q)
    {
        auto it = uid.find(unit[q]);
        if(it == uid.end())
        {
            it = uid.emplace(unit[q], int(uw.size())).first;
            uw.push_back(0.0);
        }
        uof[q] = it->second;
        uw[it->second] += weight[q];
    }

    // the units of all ranks
    int nu = int(uw.size());
    std::vector<int> cnt(P), dsp(P, 0);
    MPI_Allgather(&nu, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
    for(int r = 1; r < P; ++r)
        dsp[r] = dsp[r - 1] + cnt[r - 1];
    const int NU = dsp[P - 1] + cnt[P - 1];

    long nl = long(n);
    MPI_Allreduce(&nl, &npoints, 1, MPI_LONG, MPI_SUM, comm);
    nunits = NU;

    if(npoints == 0 || NU == 0)
        return false;

    std::vector<double> W(NU);
    MPI_Allgatherv(uw.data(), nu, MPI_DOUBLE, W.data(), cnt.data(), dsp.data(), MPI_DOUBLE, comm);

    // P contiguous parts of about equal weight: a unit to the part of its centre (the same on all ranks)
    double Wt = 0.0;
    wunit = 0.0;
    for(int u = 0; u < NU; ++u)
    {
        Wt += W[u];
        wunit = std::max(wunit, W[u]);
    }

    std::vector<int> ev(NU, 0);
    std::vector<double> we(P, 0.0);
    double c = 0.0;
    for(int u = 0; u < NU; ++u)
    {
        int e = 0;
        if(Wt > 0.0)
            e = int(double(P) * (c + 0.5 * W[u]) / Wt);
        e = std::min(std::max(e, 0), P - 1);
        ev[u] = e;
        we[e] += W[u];
        c += W[u];
    }

    wmean = Wt / double(P);
    wmax = *std::max_element(we.begin(), we.end());

    // my points by evaluator, my order inside
    send_cnt.assign(P, 0);
    std::vector<int> evq(n);
    for(int q = 0; q < n; ++q)
    {
        evq[q] = ev[dsp[me] + uof[q]];
        ++send_cnt[evq[q]];
    }

    std::vector<int> start(P, 0);
    for(int r = 1; r < P; ++r)
        start[r] = start[r - 1] + send_cnt[r - 1];

    send.assign(n, 0);
    pos.assign(n, 0);
    for(int q = 0; q < n; ++q)
    {
        pos[q] = start[evq[q]]++;
        send[pos[q]] = q;
    }

    // the points I evaluate, per owner
    recv_cnt.assign(P, 0);
    MPI_Alltoall(send_cnt.data(), 1, MPI_INT, recv_cnt.data(), 1, MPI_INT, comm);

    ev_owner.clear();
    for(int r = 0; r < P; ++r)
        ev_owner.insert(ev_owner.end(), recv_cnt[r], r);

    return true;
}

void wavegen_spread::exchange(const std::vector<double> &sbuf, const std::vector<int> &scnt,
                              std::vector<double> &rbuf, std::vector<int> &rcnt) const
{
    rcnt.assign(P, 0);
    MPI_Alltoall(const_cast<int *>(scnt.data()), 1, MPI_INT, rcnt.data(), 1, MPI_INT, comm);

    std::vector<int> sd(P, 0), rd(P, 0);
    for(int r = 1; r < P; ++r)
    {
        sd[r] = sd[r - 1] + scnt[r - 1];
        rd[r] = rd[r - 1] + rcnt[r - 1];
    }

    rbuf.resize(size_t(rd[P - 1]) + size_t(rcnt[P - 1]));

    MPI_Alltoallv(const_cast<double *>(sbuf.data()), const_cast<int *>(scnt.data()), sd.data(), MPI_DOUBLE,
                  rbuf.data(), rcnt.data(), rd.data(), MPI_DOUBLE, comm);
}
