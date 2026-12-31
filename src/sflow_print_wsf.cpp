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

#include "sflow_print_wsf.h"
#include "fdm2D.h"
#include "ghostcell.h"
#include "lexer.h"
#include "probe_core.h"
#include "reefckpt.h"
#include "runlog.h"
#include <sys/stat.h>
#include <sys/types.h>

#include "output_folder.h"
sflow_print_wsf::sflow_print_wsf(lexer *p, fdm2D *b) : fileFlushMaxCount(100)
{

    gauge_num = p->P51;
    x = p->P51_x;
    y = p->P51_y;

    if(p->mpirank == 0 && p->P51 > 0)
    {
        // open file
        output_folder_of("./REEF3D_SFLOW_WSF/REEF3D-SFLOW-WSF-HG.dat");
        const bool head = reefckpt_open(wsfout, "./REEF3D_SFLOW_WSF/REEF3D-SFLOW-WSF-HG.dat", p->I45);  // I 45: continued
        if(p->plog)
            p->plog->table_file(p, "wsf", "gauges", "./REEF3D_SFLOW_WSF/REEF3D-SFLOW-WSF-HG.dat");

        if(head)
        {
            wsfout << "number of gauges:  " << gauge_num << endl
                   << endl;
            wsfout << "x_coord     y_coord" << endl;
            for(n = 0; n < gauge_num; ++n)
                wsfout << n + 1 << "\t " << x[n] << "\t " << y[n] << endl;

            wsfout << endl
                   << endl;

            wsfout << "time";
            for(n = 0; n < gauge_num; ++n)
                wsfout << "\t P" << n + 1;

            wsfout << endl
                   << endl;
        }
    }

    //-------------------

    p->Iarray(iloc, gauge_num);
    p->Iarray(jloc, gauge_num);
    p->Iarray(flag, gauge_num);
    p->Darray(wsf, gauge_num);

    ini_location(p, b);
}

sflow_print_wsf::~sflow_print_wsf()
{
    wsfout.close();
}

void sflow_print_wsf::height_gauge(lexer *p, fdm2D *b, ghostcell *pgc, slice &f)
{
    for(n = 0; n < gauge_num; ++n)
        wsf[n] = -1.0e20;

    // the mesh refinement: the finest grid at the gauge (one rank writes it, its cell there)
    amr_points ap;
    if(amr != nullptr)
        ap.find(amr, p, gauge_num, x, y, flag);

    for(n = 0; n < gauge_num; ++n)
        if(amr == nullptr ? flag[n] > 0 : ap.mine[n] != 0)
        {
            i = iloc[n];
            j = jloc[n];

            // interpolated at the gauge between the cell centres (as nhflow_print_wsf): the value of the
            // cell that holds the gauge lay up to dx/2 away, a phase offset of k dx/2 between grids of
            // different resolution
            if(amr != nullptr && ap.f[n] != nullptr)
                wsf[n] = ap.q[n]->ccslipol4(static_cast<fdm2D *>(ap.f[n])->eta, x[n], y[n]);
            else
                wsf[n] = p->ccslipol4(f, x[n], y[n]);
        }

    pgc->globalmax(wsf, gauge_num);  // one reduction for all gauges

    // write to file
    gauge_row(p, wsfout, wsf, gauge_num, fileFlushMaxCount);
}

void sflow_print_wsf::ini_location(lexer *p, fdm2D *b)
{
    for(n = 0; n < gauge_num; ++n)
    {
        // the cell that contains the gauge (also on stretched grids): the rank that writes it
        // curvilinear grid (G 50): the gauge in physical coordinates, as the interpolation reads it (ccslipol4, geo_quad);
        // the rank whose cell holds the point writes it. XP / YP are the logical box there: with posc_i a physical
        // point was on no rank, and a point of the logical box read the first cell
        // (one grid; the blocks of a multi-block grid as before)
        if(p->geo_curv == 1 && p->geo_mb == 0)
        {
            int a = 0, c = 0;
            flag[n] = p->geo_cell(x[n], y[n], a, c) ? 1 : 0;
            iloc[n] = a;
            jloc[n] = c;
            continue;
        }

        iloc[n] = p->posc_i(x[n]);

        if(p->j_dir == 0)
            jloc[n] = 0;

        if(p->j_dir == 1)
            jloc[n] = p->posc_j(y[n]);

        if(iloc[n] >= 0 && iloc[n] < p->knox)
            if(jloc[n] >= 0 && jloc[n] < p->knoy)
                flag[n] = 1;
    }
}

int sflow_print_wsf::conv(double a)
{

    int b, c;
    double d, diff;

    c = int(a);
    d = double(c);
    diff = a - d;

    b = c;

    if(diff > 0.5)
        b = c + 1;

    if(diff <= -0.5)
        b = c - 1;

    return b;
}
