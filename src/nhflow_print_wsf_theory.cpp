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

#include "nhflow_print_wsf_theory.h"
#include "fdm.h"
#include "ghostcell.h"
#include "ioflow.h"
#include "lexer.h"
#include "output_folder.h"
#include "reefckpt.h"
#include <sys/stat.h>
#include <sys/types.h>

nhflow_print_wsf_theory::nhflow_print_wsf_theory(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    gauge_num = p->P50;
    x = p->P50_x;
    y = p->P50_y;

    if(p->P50 > 0)
    {
        gauge_num = p->P50;
        x = p->P50_x;
        y = p->P50_y;
    }

    if(p->mpirank == 0 && p->P50 > 0)
    {
        // open file
        output_folder_of("./REEF3D_NHFLOW_WSF/REEF3D-NHFLOW-WSF-HG-THEORY.dat");
        // a restart (I 45): the file of the checkpoint continues (cut back to it), its header is there
        if(reefckpt_open(wsfout, "./REEF3D_NHFLOW_WSF/REEF3D-NHFLOW-WSF-HG-THEORY.dat", p->I45))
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
    }
}

nhflow_print_wsf_theory::~nhflow_print_wsf_theory()
{
    wsfout.close();
}

void nhflow_print_wsf_theory::height_gauge(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow)
{

    // write to file
    if(p->mpirank == 0)
    {
        wsfout << setprecision(9) << p->simtime << "\t";
        for(n = 0; n < gauge_num; ++n)
            wsfout << setprecision(9) << pflow->wave_fsf(p, pgc, x[n]) - p->wd << "  \t  ";
        wsfout << endl;
    }
}
