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

#ifndef WAVEGEN_SPREAD_H_
#define WAVEGEN_SPREAD_H_

#include<mpi.h>
#include<vector>

// Work at points that lie on a few ranks (the generation-zone columns of the relaxation zone) evaluated
// in about equal shares by all ranks: each rank owns its points, every point has an evaluator rank. The
// points are split in units (points whose evaluation shares state go together: a unit stays whole on one
// evaluator); the units of all ranks, in the order of the ranks and in each rank by their first point,
// are cut into P contiguous parts of about equal weight. Rank e evaluates part e.
//
// build: once, collective. exchange: per call, collective; any number of values per point, in either
// direction (owner -> evaluator in the order of `send`, evaluator -> owner in the order it received).
class wavegen_spread
{
public:
    // unit and weight of my points (in my order); false: no point on any rank
    bool build(MPI_Comm comm, const std::vector<int> &unit, const std::vector<double> &weight);

    // sbuf: the values for rank r at [sum scnt[<r], +scnt[r]); rbuf, rcnt: the same from every rank
    void exchange(const std::vector<double> &sbuf, const std::vector<int> &scnt,
                  std::vector<double> &rbuf, std::vector<int> &rcnt) const;

    std::vector<int> send;          // my points in the order they are sent: by evaluator, in my order inside
    std::vector<int> pos;           // my point q -> its place in send
    std::vector<int> send_cnt;      // my points per evaluator
    std::vector<int> recv_cnt;      // the points I evaluate, per owner
    std::vector<int> ev_owner;      // the points I evaluate (in the order received): their owner

    long npoints = 0;               // points of all ranks
    long nunits = 0;                // units of all ranks
    double wmean = 0.0, wmax = 0.0; // weight per evaluator: mean, largest
    double wunit = 0.0;             // largest unit

private:
    MPI_Comm comm = MPI_COMM_NULL;
    int P = 1;
};

#endif
