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

#include "nhflow_probe_press.h"
#include "fdm_nhf.h"
#include "ghostcell.h"
#include "lexer.h"
#include "output_folder.h"
#include "probe_core.h"
#include <sys/stat.h>
#include <sys/types.h>

nhflow_probe_press::nhflow_probe_press(lexer *p, fdm_nhf *d) : probenum(p->P64)
{

    p->Iarray(iloc, probenum);
    p->Iarray(jloc, probenum);
    p->Iarray(kloc, probenum);
    p->Iarray(flag, probenum);
    p->Darray(val, probenum * 1);

    pout = new ofstream[probenum];

    if(p->mpirank == 0 && probenum > 0)
    {
        cout << "probepoint_num: " << probenum << endl;
        // open file
        for(n = 0; n < probenum; ++n)
        {
            sprintf(name, "./REEF3D_NHFLOW_ProbePoint/REEF3D-NHFLOW-Probe_Press-%i.dat", n + 1);

            output_folder_of(name);
            pout[n].open(name);

            pout[n] << "Pressure Probe ID:  " << n + 1 << endl
                    << endl;
            pout[n] << "x_coord     y_coord     z_coord" << endl;

            pout[n] << n + 1 << "\t " << p->Xout(p->P64_x[n], p->P64_y[n]) << "\t " << p->Yout(p->P64_x[n], p->P64_y[n]) << "\t " << p->P64_z[n] << endl;

            pout[n] << endl
                    << endl;

            pout[n] << "t \t P " << endl;
        }
    }
}

nhflow_probe_press::~nhflow_probe_press()
{
    for(n = 0; n < probenum; ++n)
        pout[n].close();

    delete[] pout;
}

void nhflow_probe_press::start(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double xp, yp, zp;

    ini_location(p, d);

    // the mesh refinement: the finest grid at the probe (one rank writes it)
    amr_points ap;
    if(amr != nullptr)
        ap.find(amr, p, probenum, p->P64_x, p->P64_y, flag);

    for(n = 0; n < probenum; ++n)
    {
        pval = -1.0e20;

        if(amr == nullptr ? flag[n] > 0 : ap.mine[n] != 0)
        {
            xp = p->P64_x[n];
            yp = p->P64_y[n];
            zp = p->P64_z[n];

            lexer *q = p;
            fdm_nhf *g = d;
            if(amr != nullptr && ap.f[n] != nullptr)
            {
                q = ap.q[n];
                g = static_cast<fdm_nhf *>(ap.f[n]);
            }

            // the non-hydrostatic pressure P lives on the vertical cell faces (FIJK, kmax+2 levels),
            // so it is read with the face interpolation ccipol7V as in nhflow_force_forcecalc.cpp;
            // ccipol4V is for cell-centred arrays (IJK) and reads P with the wrong layout
            pdyn = q->ccipol7V(g->P, g->WL, g->bed, xp, yp, zp);
            etaval = q->ccslipol4(g->eta, xp, yp);
            phs = (p->wd + etaval - zp) * p->W1 * fabs(p->W22);

            pval = pdyn + phs;

            if(zp > p->wd + etaval)
                pval = 0.0;
        }

        val[n * 1 + 0] = pval;
    }

    probe_rows(p, pgc, pout, val, probenum, 1);
}

void nhflow_probe_press::ini_location(lexer *p, fdm_nhf *d)
{
    int check;

    for(n = 0; n < probenum; ++n)
    {
        check = 0;

        // curvilinear grid (G 50): the probe in physical coordinates, as the interpolation reads it (geo_quad); the rank
        // whose cell holds the point writes it (XP / YP are the logical box there)
        if(p->geo_curv == 1 && p->geo_mb == 0)
        {
            int a = 0, b = 0;
            flag[n] = p->geo_cell(p->P64_x[n], p->P64_y[n], a, b) ? 1 : 0;
            iloc[n] = a;
            jloc[n] = b;
            continue;
        }

        iloc[n] = p->posc_i(p->P64_x[n]);

        if(p->j_dir == 0)
            jloc[n] = 0;

        if(p->j_dir == 1)
            jloc[n] = p->posc_j(p->P64_y[n]);

        if(iloc[n] >= 0 && iloc[n] < p->knox)
            if((jloc[n] >= 0 && jloc[n] < p->knoy) || p->j_dir == 0)
                check = 1;

        if(check == 1)
            flag[n] = 1;
    }
}
