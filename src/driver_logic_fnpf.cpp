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

#include "6DOF_header.h"
#include "benchmark_header.h"
#include "concentration_header.h"
#include "convection_header.h"
#include "driver.h"
#include "fdm_header.h"
#include "field_header.h"
#include "fnpf_amr.h"
#include "fnpf_iwave.h"
#include "freesurface_header.h"
#include "ghostcell.h"
#include "heat_header.h"
#include "lexer.h"
#include "momentum_header.h"
#include "pressure_header.h"
#include "sediment_header.h"
#include "solver_header.h"
#include "turbulence_header.h"
#include "waves_header.h"

void driver::logic_fnpf()
{
    if(p->mpirank == 0)
        cout << "creating objects" << endl;

    // still-water level and depth reference: also without wave generation (B 90 0), where the wave
    // library (wave_lib_parameters: wd = phimean) does not set wd and the water depth would be zero
    p->phimean = p->wd = p->F60;

    // time stepping
    pftstep = new fnpf_timestep(p);

    // Printer
    pprint = new printer_fnpf(p, c, pgc);

    // IOFlow
    if(p->B60 == 0 && p->B90 == 0 && p->B180 == 0)
        pflow = new ioflow_v(p, pgc, pBC);

    if(p->B90 >= 1)
        pflow = new iowave(p, pgc, pBC);

    //  Laplace Solver
    if(p->N10 == 0)
        plapsolv = new solver_void(p, a, pgc);

    if(p->N10 == 1)
        plapsolv = new reefmg(p, pgc, p->N10, p->N11);

    if(p->N10 == 3 && p->j_dir == 0)
        plapsolv = new bicgstab_ijk(p, a, pgc);

    if(p->N10 == 3 && p->j_dir == 1)
        plapsolv = new bicgstab_ijk(p, a, pgc);

#ifdef REEF3D_USE_HYPRE
    if(p->N10 >= 10 && p->N10 < 20)
        plapsolv = new hypre_struct(p, pgc, p->N10, p->N11);

    if(p->N10 >= 20 && p->N10 < 30)
        plapsolv = new hypre_aij(p, a, pgc);

    if(p->N10 >= 30 && p->N10 < 40)
        plapsolv = new hypre_sstruct(p, a, pgc);
#endif

    //  Voids
    pturb = new kepsilon_void(p, a, pgc);

    pdata = new expdata_void(p, a, pgc);

    pconc = new concentration_void(p, a, pgc);

    pheat = new heat_void(p, a, pgc);

    psed = new sediment_void();

    preini = new reini_void(p);

    pfsfdisc = new convection_void(p);

    //  Wave Models

    // A 328 not set: the sigma cross terms implicit with RK4 (REEFMG). Lagged by a stage (A 328 0) RK4 loses
    // wave height at its larger step; RK3 keeps the lagged terms
    if(p->A328 < 0)
        p->A328 = (p->A310 == 4 && p->N10 == 1) ? 1 : 0;

    if(p->A310 == 3)
        ppfsg = new fnpf_RK3(p, c, pgc);

    if(p->A310 == 4)
        ppfsg = new fnpf_RK4(p, c, pgc);

    // theta-Robin, prototype (2D, serial)
    if(p->A310 == 5)
        ppfsg = new fnpf_theta(p, c, pgc);

    //  Mesh refinement
    if(p->G1 > 0)
    {
        pfamr = new fnpf_amr(p, c, pgc);
        ppfsg->attach_amr(pfamr);
    }

    //  Two-layer internal waves: a separate model with its own sigma grids,
    //  replaces the single-layer time stepping
    if(p->A450 > 0)
        piw = new fnpf_iwave(p, c, pgc);
}
