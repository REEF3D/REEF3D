/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#ifndef SFLOW_VTP_FSF_H_
#define SFLOW_VTP_FSF_H_

#include<string>
#include"increment.h"
#include"amr_grid_lookup.h"
#include"vtp3D.h"
#include<functional>

class lexer;
class amr_column_lookup;
class fdm2D;
class ghostcell;
class ioflow;
class sediment;
class sflow_print_wsf;
class gage_discharge_section;
class sflow_print_wsf_theory;
class sflow_print_wsfline;
class sflow_print_wsfline_y;
class sflow_print_probe_da;
class sflow_turbulence;
class sflow_state;
class fnpf_print_Hs;
class sflow_print_max;
class netcdf_output;

using namespace std;

class sflow_vtp_fsf : public increment, private vtp3D
{
public:
    // the mesh refinement: the wave gauges (P 51) and the probes (P 63) on the finest grid
    void amr_columns(const amr_column_lookup*);

    sflow_vtp_fsf(lexer*,fdm2D*,ghostcell*);
    virtual ~sflow_vtp_fsf() = default;

    void start(lexer*,fdm2D*,ghostcell*,ioflow*,sflow_turbulence*,sediment*);
    void print2D(lexer*,fdm2D*,ghostcell*,sflow_turbulence*,sediment*);
    // the end of a run (N 45, N 41, S 19): the last state, unless the last step wrote it
    void print_end(lexer*,fdm2D*,ghostcell*,sflow_turbulence*,sediment*);
    void flush_outputs();   // a rebalance stop (G 46)

    // the maxima (P 112, P 115): written at the end of the run, in the checkpoints
    void finish(lexer*,fdm2D*,ghostcell*);
    void ckpt_fields(const std::function<void(const char*, char, double*)>&, const std::function<void(const char*, char, int*)>&);
    sflow_print_max* maxima() {return pmax;}   // N 60: the maxima of the run kept on the device

private:
    void pvtp(lexer*,fdm2D*,ghostcell*,sflow_turbulence*,sediment*,int);
    int last_print = -1;    // the iteration of the last output (print_end)
    amr_rim rim;            // multi-block grid: the ring of the native grid (reefamr_rim.h)

    char name[200];
    int n,iin,offset[200];
    float ffn;
    std::string conn_cache;     // connectivity of the piece and its offsets (print2D)
    long conn_key[6] = {0,0,0,0,0,0};

    sflow_print_wsf *pwsf;
    gage_discharge_section *pdischarge = nullptr;    // P 167
    sflow_print_wsf_theory *pwsf_theory;
    sflow_print_wsfline *pwsfline;
    sflow_print_wsfline_y *pwsfline_y;
    sflow_print_probe_da *pprobe;
    sflow_state *pstate;
    fnpf_print_Hs *phs;
    sflow_print_max *pmax = nullptr;
    netcdf_output *pnc = nullptr;       // P 17
};

#endif
