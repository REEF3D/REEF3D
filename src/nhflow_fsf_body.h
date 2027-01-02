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

#ifndef NHFLOW_FSF_BODY_H_
#define NHFLOW_FSF_BODY_H_

#include"increment.h"
#include"slice4.h"
#include<functional>
#include<vector>
#include<fstream>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;
class sixdof;
class ioflow;

using namespace std;

// Water level in the columns pierced by a floating body (X 13 1, NHFLOW direct forcing X 10 1/2).
// See nhflow_fsf_body.cpp. Called by nhflow_momentum_RK2/RK3 once per RK stage:
//   level()     after the water level update of the stage (phase_F, before omega_update)
//   momentum()  before velcalc of the same stage (phase_P1): UH, VH, WH of the changed columns
//   print()     last stage, after the reforcing (phase_P2): log REEF3D_NHFLOW_6DOF/REEF3D_6DOF_pierced.dat (X 19)

class nhflow_fsf_body : public increment
{
public:
    nhflow_fsf_body(lexer*);
    virtual ~nhflow_fsf_body();

    void level(lexer*, fdm_nhf*, ghostcell*, sixdof*, ioflow*, int, slice&, double);
    void momentum(lexer*, double*, double*, double*);
    void print(lexer*, fdm_nhf*, ghostcell*, slice&);

    // mesh refinement patches (nhflow_amr): treated like level 0, local to the patch (no
    // communication, no log); the hull is at the pose of the stage (nhflow_amr_6dof)
    void set_patch() {patch=true;}

    // semi-implicit step: the level of the pierced columns follows the surrounding one with a time lag (follow())
    void set_lag() {lag=true;}

    // checkpoints (P 48, I 45): the footprint of the last stage and the harmonic extension (the start
    // of the next solve)
    void ckpt_fields(const std::function<void(const char*, char, double*)> &fd) { fd("fsfbody_Hb",'S',Hb.V); fd("fsfbody_etaext",'S',etaext.V); }

private:
    void solve(lexer*, fdm_nhf*, ghostcell*);
    void set_level(lexer*, fdm_nhf*, slice&, double, double);
    double normal_width(lexer*, slice&);
    double follow(lexer*, double);
    void ring(lexer*, fdm_nhf*);
    double cut_water(lexer*, fdm_nhf*, ghostcell*, slice&, double);
    double surface_open(lexer*, fdm_nhf*, slice&);
    double gsum(ghostcell*, double);
    int gsum_i(ghostcell*, int);

    slice4 Hb,Hbold,etaext,ratio,phitop;
    slice4 dwater;                  // X 15 11: change of the water of a footprint column by its new level [m3], see cut_water
    vector<int> fi,fj;              // interior columns with Hb > 0 on this rank
    vector<int> ri,rj;              // free columns around the footprint (volume of the transition columns)
    double aring;                   // their area on this rank
    double alpha_last;              // alpha of the stage of the last level() (momentum budget, nhflow_srchull.h)
    double dVcomp;                  // volume returned to the ring, summed over the run (global)
    ioflow *pflow_ = nullptr;

    int mode,gcval_eta;
    bool patch,told,lag;
    int nfoot;                      // global number of columns with Hb > 0 (last stage)
    int itstep;                     // SOR sweeps since the last log line
    bool pending;                   // level() changed WL, momentum() not yet applied
    double omega;                   // SOR factor
    double dVcore,dVedge;           // level change x area since the last log line, Hb = 1 and 0 < Hb < 1
    double dVedge_sum;              // 0 < Hb < 1 summed over the run (upper bound of the change of real water)
    double tstep,ttot;              // wall time since the last log line, of the run
    double starttime;

    ofstream out;
};

#endif
