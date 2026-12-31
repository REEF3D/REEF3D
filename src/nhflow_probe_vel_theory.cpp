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

#include "nhflow_probe_vel_theory.h"
#include "fdm_nhf.h"
#include "ghostcell.h"
#include "ioflow.h"
#include "lexer.h"
#include "output_folder.h"
#include "probe_core.h"
#include <sys/stat.h>
#include <sys/types.h>

nhflow_probe_vel_theory::nhflow_probe_vel_theory(lexer *p, fdm_nhf *d) : probenum(p->P66)
{

    p->Iarray(iloc, probenum);
    p->Iarray(jloc, probenum);
    p->Iarray(kloc, probenum);
    p->Iarray(flag, probenum);
    p->Darray(val, probenum * 3);

    pout = new ofstream[probenum];

    if(p->mpirank == 0 && probenum > 0)
    {
        cout << "probepoint_num: " << probenum << endl;
        // open file
        for(n = 0; n < probenum; ++n)
        {
            sprintf(name, "./REEF3D_NHFLOW_ProbePoint/REEF3D-NHFLOW-Vel-Probe-Theory-%i.dat", n + 1);

            output_folder_of(name);
            pout[n].open(name);

            pout[n] << "Vel Probe Theory ID:  " << n + 1 << endl
                    << endl;
            pout[n] << "x_coord     y_coord     z_coord" << endl;

            pout[n] << n + 1 << "\t " << p->Xout(p->P66_x[n], p->P66_y[n]) << "\t " << p->Yout(p->P66_x[n], p->P66_y[n]) << "\t " << p->P66_z[n] << endl;

            pout[n] << endl
                    << endl;

            pout[n] << "t \t U \t V \t W " << endl;
        }
    }
}

nhflow_probe_vel_theory::~nhflow_probe_vel_theory()
{
    for(n = 0; n < probenum; ++n)
        pout[n].close();

    delete[] pout;
}

void nhflow_probe_vel_theory::start(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow)
{
    double xp, yp, zp;

    ini_location(p, d);

    for(n = 0; n < probenum; ++n)
    {
        uval = vval = wval = -1.0e20;

        if(flag[n] > 0)
        {
            xp = p->P66_x[n];
            yp = p->P66_y[n];
            zp = p->P66_z[n];

            uval = pflow->wave_xvel(p, pgc, xp, yp, zp);
            vval = pflow->wave_yvel(p, pgc, xp, yp, zp);
            wval = pflow->wave_zvel(p, pgc, xp, yp, zp);

            etaval = p->ccslipol4(d->eta, xp, yp);

            if(zp > p->wd + etaval)
                uval = vval = wval = 0.0;
        }

        val[n * 3 + 0] = uval;
        val[n * 3 + 1] = vval;
        val[n * 3 + 2] = wval;
    }

    probe_rows(p, pgc, pout, val, probenum, 3);
}

void nhflow_probe_vel_theory::ini_location(lexer *p, fdm_nhf *d)
{
    int check;

    for(n = 0; n < probenum; ++n)
    {
        check = 0;

        iloc[n] = p->posc_i(p->P66_x[n]);

        if(p->j_dir == 0)
            jloc[n] = 0;

        if(p->j_dir == 1)
            jloc[n] = p->posc_j(p->P66_y[n]);

        // curvilinear grid (G 50): the probe in physical coordinates (XP / YP are the logical box there)
        if(p->geo_curv == 1 && p->geo_mb == 0)
        {
            int a = 0, b = 0;
            if(!p->geo_cell(p->P66_x[n], p->P66_y[n], a, b))
                continue;
            iloc[n] = a;
            jloc[n] = b;
        }

        kloc[n] = p->posf_sig(iloc[n], jloc[n], p->P66_z[n]);

        check = boundcheck(p, iloc[n], jloc[n], kloc[n], 0);
        if(check == 1)
            flag[n] = 1;
    }
}
