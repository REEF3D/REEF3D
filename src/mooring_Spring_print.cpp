/*--------------------------------------------------------------------
REEF3D
Copyright 2018-2026 Tobias Martin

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
Author: Tobias Martin
--------------------------------------------------------------------*/

#include "6DOF_output_dir.h"
#include "ghostcell.h"
#include "lagoon_nets.h"
#include "lexer.h"
#include "mooring_Spring.h"
#include "output_folder.h"
#include "runlog.h"
#include <sys/stat.h>

void mooring_Spring::print(lexer *p)
{
    int num = 0;

    if(p->P15 == 1)
        num = p->printcount_sixdof;

    if(p->P15 == 2)
        num = p->count;

    if(num < 0)
        num = 0;

    if(p->mpirank == 0)
    {
        eTout << p->simtime << " \t " << T << endl;
    }

    if(
        p->mpirank == 0 && (((p->count % p->P20 == 0) && p->P30 < 0.0) || (p->simtime > printtime && p->P30 > 0.0) || p->count == 0))
    {
        printtime += p->P30;

        sprintf(name, "%s_Mooring/REEF3D-Mooring-%08i-%06i.vtk", sixdof_output_dir(p), line, num);

        // P 18: the spring in the LAGOON store as well (lagoon_moorings); P 18 1: instead of the .vtk file
        lagoon_line_points k;
        k.xyz = {float(p->X311_xs[line]), float(p->X311_ys[line]), float(p->X311_zs[line]),
                 float(p->X311_xe[line]), float(p->X311_ye[line]), float(p->X311_ze[line])};
        k.bars = {0, 1};
        k.tension = {float(T), float(T)};
        const bool stored = lagoon_moorings::output(p, line, num, std::move(k));

        if(!(stored && p->P18 == 1))
        {
            // Print results
            output_folder_of(name);  // the folder with the first file
            ofstream result;
            output_folder_of(name);
            result.open(name, ios::binary);

            result << "# vtk DataFile Version 2.0" << endl;
            result << "Mooring line " << line << endl;
            result << "ASCII \nDATASET POLYDATA" << endl;
            result << "POINTS " << 2 << " float" << endl;

            result << p->X311_xs[line] << " " << p->X311_ys[line] << " " << p->X311_zs[line] << endl;
            result << p->X311_xe[line] << " " << p->X311_ye[line] << " " << p->X311_ze[line] << endl;

            result << "\nLINES " << 1 << " " << 3 << endl;

            result << "2 " << 0 << " " << 1 << endl;

            result << "\nPOINT_DATA " << 2 << endl;
            result << "SCALARS Tension float 1 \nLOOKUP_TABLE default" << endl;

            result << T << endl;
            result << T << endl;

            result.close();
            char sname[32];
            snprintf(sname, sizeof(sname), "mooring%i", line);
            if(p->plog)
                p->plog->written(p, num, sname, "mooring", name, 0);
        }
    }
}
