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

#include "fnpf_print_wsf.h"
#include "fdm2D.h"
#include "fdm_fnpf.h"
#include "ghostcell.h"
#include "lexer.h"
#include "probe_core.h"
#include "reefckpt.h"
#include "runlog.h"
#include <sys/stat.h>
#include <sys/types.h>

#include "output_folder.h"
fnpf_print_wsf::fnpf_print_wsf(lexer *p, fdm_fnpf *c) : fileFlushMaxCount(100)
{

    gauge_num = p->P51;
    x = p->P51_x;
    y = p->P51_y;

    if(p->mpirank == 0 && p->P51 > 0)
    {
        // open WSF file
        output_folder_of("./REEF3D_FNPF_WSF/REEF3D-FNPF-WSF-HG.dat");
        const bool head = reefckpt_open(wsfout, "./REEF3D_FNPF_WSF/REEF3D-FNPF-WSF-HG.dat", p->I45);  // I 45: continued
        if(p->plog)
            p->plog->table_file(p, "wsf", "gauges", "./REEF3D_FNPF_WSF/REEF3D-FNPF-WSF-HG.dat");

        if(head)
        {
            wsfout << "number of gauges:  " << gauge_num << endl
                   << endl;
            wsfout << "x_coord     y_coord" << endl;
            for(n = 0; n < gauge_num; ++n)
                wsfout << n + 1 << "\t " << p->Xout(x[n], y[n]) << "\t " << p->Yout(x[n], y[n]) << endl;

            wsfout << endl
                   << endl;

            wsfout << "time";
            for(n = 0; n < gauge_num; ++n)
                wsfout << "\t P" << n + 1;

            wsfout << endl;
        }

        if(p->P57 == 1 || p->P57 == 3)
        {
            // open rise velovity file
            output_folder_of("./REEF3D_FNPF_WSF/REEF3D-FNPF-Rise-Velocity.dat");
            if(reefckpt_open(detaout, "./REEF3D_FNPF_WSF/REEF3D-FNPF-Rise-Velocity.dat", p->I45))  // I 45: continued
            {
                detaout << "number of rise velocity gauges:  " << gauge_num << endl
                        << endl;
                detaout << "x_coord     y_coord" << endl;
                for(n = 0; n < gauge_num; ++n)
                    detaout << n + 1 << "\t " << x[n] << "\t " << y[n] << endl;

                detaout << endl
                        << endl;

                detaout << "time";
                for(n = 0; n < gauge_num; ++n)
                    detaout << "\t P" << n + 1;

                detaout << endl;
            }
        }

        if(p->P57 == 2 || p->P57 == 3)
        {
            // open horizontal velocity file
            output_folder_of("./REEF3D_FNPF_WSF/REEF3D-FNPF-Horiontal-FSF-Velocity.dat");
            if(reefckpt_open(Uhorzout, "./REEF3D_FNPF_WSF/REEF3D-FNPF-Horiontal-FSF-Velocity.dat", p->I45))  // I 45: continued
            {
                Uhorzout << "number of horizontal fsf velocity gauges:  " << gauge_num << endl
                         << endl;
                Uhorzout << "x_coord     y_coord" << endl;
                for(n = 0; n < gauge_num; ++n)
                    Uhorzout << n + 1 << "\t " << x[n] << "\t " << y[n] << endl;

                Uhorzout << endl
                         << endl;

                Uhorzout << "time";
                for(n = 0; n < gauge_num; ++n)
                    Uhorzout << "\t P" << n + 1;

                Uhorzout << endl;
            }
        }
    }

    //-------------------

    p->Iarray(iloc, gauge_num);
    p->Iarray(jloc, gauge_num);
    p->Iarray(flag, gauge_num);
    p->Darray(wsf, gauge_num);

    ini_location(p, c);
}

fnpf_print_wsf::~fnpf_print_wsf()
{
    wsfout.close();
}

void fnpf_print_wsf::height_gauge(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f)
{

    fill_eta(p, c, pgc, f);

    // write to file
    gauge_row(p, wsfout, wsf, gauge_num, fileFlushMaxCount);

    // Rise Velocity

    // Horionztal Velocity
}

void fnpf_print_wsf::fill_eta(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f)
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
                wsf[n] = ap.q[n]->ccslipol4(static_cast<fdm_fnpf *>(ap.f[n])->eta, x[n], y[n]);
            else
                wsf[n] = p->ccslipol4(f, x[n], y[n]);
        }

    pgc->globalmax(wsf, gauge_num);  // one reduction for all gauges
}

void fnpf_print_wsf::ini_location(lexer *p, fdm_fnpf *c)
{
    for(n = 0; n < gauge_num; ++n)
    {
        // the cell that contains the gauge: the rank that writes it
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
