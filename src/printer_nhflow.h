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

#ifndef PRINTER_NHFLOW_H_
#define PRINTER_NHFLOW_H_

#include"printer.h"
#include"amr_grid_lookup.h"
#include"increment.h"

#include"vtks.h"

class fdm_nhf;
class ioflow;
class sediment;
class nhflow_print_wsf;
class gage_discharge_section;
class nhflow_print_wsf_theory;
class nhflow_print_wsfline;
class nhflow_print_wsfline_y;
class nhflow_print_timeavg_wsfline;
class nhflow_print_timeavg_wsfline_y;
class nhflow_timeavg_vel_profile;
class nhflow_print_runup_gage_x;
class nhflow_print_runup_max_gage_x;
class nhflow_profile_u;
class nhflow_depavg_vel_lineprobe;
class nhflow_depandtime_avg_vel_lineprobe;
class nhflow_vtp_fsf;
class netcdf_output;
class nhflow_vtp_bed;
class nhflow_scour;
class nhflow_state;
class nhflow_breaking_log;
class nhflow_probe_vel;
class nhflow_print_scour;
class nhflow_probe_press;
class nhflow_probe_vel_theory;
class nhflow_print_Hs;
class nhflow_turbulence;
class nhflow_force;
class nhflow_force_ale;
class lagoon_output;
class bedshear_probe;
class bedshear_max;

using namespace std;

class printer_nhflow final : public printer, public increment
{

public:
    void amr_columns(lexer*, const amr_column_lookup*) override;

    printer_nhflow(lexer*,fdm_nhf*,ghostcell*);
    virtual ~printer_nhflow() = default;
    void start(lexer*,fdm_nhf*,ghostcell*,ioflow*,nhflow_turbulence*,sediment*) override final;
    void print_stop(lexer*,fdm_nhf*,ghostcell*,ioflow*,nhflow_turbulence*,sediment*) override final;
    void print_end(lexer*,fdm_nhf*,ghostcell*,ioflow*,nhflow_turbulence*,sediment*) override final;
    void ckpt_state(std::vector<double>&) override;
    void ckpt_restore(const std::vector<double>&) override;
    void flush_outputs() override;

private:
    amr_rim rim;            // multi-block grid: the ring of the native grid (reefamr_rim.h)
    void rim_fields(class reefamr_rim&, lexer*, fdm_nhf*, nhflow_turbulence*);
    bool bed_printed = false;   // the fixed bed of this run (also after a restart, I 45: a new LAGOON store)
    void print(lexer*,fdm_nhf*,ghostcell*,nhflow_turbulence*,sediment*);
    void print_fsf(lexer*,fdm_nhf*,ghostcell*,sediment*,nhflow_turbulence*);
    void print_bed(lexer*,fdm_nhf*,ghostcell*,sediment*);   // the bed with the free surface (S 10 > 0 or P 187)
    int last_print = -1;    // the iteration of the last volume output (print_end)
    int last_fsf = -1;      // and of the last free surface output (with the bed, S 10)
    void parallel(lexer*,fdm_nhf*,ghostcell*,nhflow_turbulence*,sediment*,int);

    vtk3D *outputFormat;
    bool initial_print = true;
    size_t file_offset = 0;

    char name[200];
    int n,iin,offset[200];
    float ffn;
    int jj;
    int gcval_phi,gcval_phiext;
    double *printtime_wT;
    double *printfsftime_wT;
    int *printfsfiter_wI;

    int printcount;
    int nP35 = 0, nP185 = 0;        // sizes of printtime_wT, printfsftime_wT

    nhflow_print_wsf *pwsf = nullptr;
    gage_discharge_section *pdischarge = nullptr;    // P 167
    nhflow_print_wsf_theory *pwsf_theory;
    nhflow_print_wsfline *pwsfline;
    nhflow_print_wsfline_y *pwsfline_y;
    nhflow_print_timeavg_wsfline *ptimeavgwsfline;
    nhflow_print_timeavg_wsfline_y *ptimeavgwsfline_y;
    nhflow_timeavg_vel_profile *ptimeavgvelprofile;
    nhflow_print_runup_gage_x *prunupx;
    nhflow_print_runup_max_gage_x *prunupmaxx = nullptr;
    nhflow_profile_u *puprofile;
    nhflow_depavg_vel_lineprobe *pdepavgline;
    nhflow_depandtime_avg_vel_lineprobe *pdepandtimeavgline;
    nhflow_vtp_fsf *pfsf = nullptr;
    netcdf_output *pnc = nullptr;       // P 17
    nhflow_vtp_bed *pbed = nullptr;
    nhflow_scour *pscourbed = nullptr;  // P 187: scour parameters in the bed output, P 198: scour gauges
    nhflow_state *pstate;
    nhflow_breaking_log *pbreaklog;
    nhflow_probe_vel *pvel;
    nhflow_print_scour *pscour = nullptr;  // P 83, P 84: scour gauges
    nhflow_probe_vel_theory *pveltheo;
    nhflow_probe_press *ppressprobe;
    nhflow_print_Hs *phs;
    nhflow_force **pforce;
    nhflow_force_ale **pforce_ale;
    int nale = 0;
    ghostcell *pg = nullptr;
    lagoon_output *plagoon = nullptr;  // P 18: LAGOON store of the volume

};

#endif
