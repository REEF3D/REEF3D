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

#ifndef SFLOW_VTP_BED_H_
#define SFLOW_VTP_BED_H_

#include "increment.h"
#include "vtp3D.h"

class lexer;
class fdm2D;
class ghostcell;
class sediment;

#include <vector>

using namespace std;

class sflow_vtp_bed : public increment, public vtp3D
{
public:
    sflow_vtp_bed(lexer *);
    virtual ~sflow_vtp_bed() = default;
    void start(lexer *, fdm2D *, ghostcell *, sediment *);
    // the end of a run (N 45, N 41, S 19): the last bed, unless the last step wrote it
    void print_end(lexer *, fdm2D *, ghostcell *, sediment *);

    // checkpoints (P 48, I 45): the counter and the time of the next output
    void ckpt_state(vector<double> &v) const
    {
        v.push_back(printbedcount);
        v.push_back(printbedtime);
    }
    void ckpt_restore(const vector<double> &v, size_t &k)
    {
        if(k + 2 <= v.size())
        {
            printbedcount = int(v[k]);
            printbedtime = v[k + 1];
        }
        k += 2;
    }

private:
    void print2D(lexer *, fdm2D *, ghostcell *, sediment *);
    bool bed_due(lexer *, fdm2D *, ghostcell *);
    void pvtp(lexer *, sediment *, int);

    char name[200];
    int n, iin, offset[200];
    float ffn;
    int printbedcount;
    double printbedtime;
    double bedsum1 = 0.0, bedsum2 = 0.0;  // the bed of the last piece written (bed_due)
    bool bedfirst = true;
    int last_print = -1;  // the iteration of the last output (print_end)
};
#endif
