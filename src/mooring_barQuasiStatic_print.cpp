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
#include "mooring_barQuasiStatic.h"
#include "output_folder.h"
#include "runlog.h"
#include <sys/stat.h>

void mooring_barQuasiStatic::print(lexer *p, ghostcell *pgc)
{
    int num = 0;

    if(p->P15 == 1)
        num = p->printcount_sixdof;

    if(p->P15 == 2)
        num = p->count;

    if(num < 0)
        num = 0;

    // Print tension forces: at the fairlead (T) and at the anchor (T_anchor; on the bed: the horizontal force)
    if(p->mpirank == 0)
    {
        if(broken == true)
            eTout << p->simtime << " \t " << 0.0 << " \t " << 0.0 << endl;

        if(broken == false)
            eTout << p->simtime << " \t " << T[sigma + 1] << " \t " << T[0] << endl;
    }

    // Print line
    if(
        p->mpirank == 0 && (((p->count % p->P20 == 0) && p->P30 < 0.0) || (p->simtime > printtime && p->P30 > 0.0) || p->count == 0))
    {
        printtime += p->P30;

        sprintf(name, "%s_Mooring/REEF3D-Mooring-%08i-%06i.vtk", sixdof_output_dir(p), line, num);

        // P 18: the line in the LAGOON store as well (lagoon_moorings); P 18 1: instead of the .vtk file
        lagoon_line_points k;
        for(int n = 0; n < sigma + 2; ++n)
        {
            k.xyz.insert(k.xyz.end(), {float(x[n]), float(y[n]), float(z[n])});
            k.tension.push_back(float(T[n]));
        }
        for(int n = 0; n < sigma + 1; ++n)
            k.bars.insert(k.bars.end(), {n, n + 1});
        const bool stored = lagoon_moorings::output(p, line, num, std::move(k));

        if(!(stored && p->P18 == 1))
        {
            output_folder_of(name);  // the folder with the first file
            ofstream result;
            output_folder_of(name);
            result.open(name, ios::binary);

            result << "# vtk DataFile Version 2.0" << endl;
            result << "Mooring line " << line << endl;
            result << "ASCII \nDATASET POLYDATA" << endl;
            result << "POINTS " << sigma + 2 << " float" << endl;

            for(int n = 0; n < sigma + 2; ++n)
            {
                result << x[n] << " " << y[n] << " " << z[n] << endl;
            }

            result << "\nLINES " << sigma + 1 << " " << (sigma + 1) * 3 << endl;

            for(int n = 0; n < sigma + 1; ++n)
            {
                result << "2 " << n << " " << n + 1 << endl;
            }

            result << "\nPOINT_DATA " << sigma + 2 << endl;
            result << "SCALARS Tension float 1 \nLOOKUP_TABLE default" << endl;

            for(int n = 0; n < sigma + 2; ++n)
            {
                result << T[n] << endl;
            }
            result.close();
            char sname[32];
            snprintf(sname, sizeof(sname), "mooring%i", line);
            if(p->plog)
                p->plog->written(p, num, sname, "mooring", name, 0);
        }
    }
}

void mooring_barQuasiStatic::buildLine(lexer *p, ghostcell *pgc)
{
    x[0] = p->X311_xs[line];
    y[0] = p->X311_ys[line];
    z[0] = p->X311_zs[line];
    T[0] = fabs(A[0][0]);

    x[1] = x[0] + 0.5 * l[1] * f[0][0];
    y[1] = y[0] + 0.5 * l[1] * f[0][1];
    z[1] = z[0] + 0.5 * l[1] * f[0][2];

    for(int cnt = 2; cnt < sigma + 1; cnt++)
    {
        x[cnt] = x[cnt - 1] + 0.5 * (l[cnt] + l[cnt - 1]) * f[cnt - 1][0];
        y[cnt] = y[cnt - 1] + 0.5 * (l[cnt] + l[cnt - 1]) * f[cnt - 1][1];
        z[cnt] = z[cnt - 1] + 0.5 * (l[cnt] + l[cnt - 1]) * f[cnt - 1][2];

        T[cnt - 1] = fabs(A[cnt - 1][cnt - 1]);
    }
    x[sigma + 1] = x[sigma] + 0.5 * (l[sigma]) * f[sigma][0];
    y[sigma + 1] = y[sigma] + 0.5 * (l[sigma]) * f[sigma][1];
    z[sigma + 1] = z[sigma] + 0.5 * (l[sigma]) * f[sigma][2];

    T[sigma] = T[sigma + 1] = fabs(A[sigma - 1][sigma]);
}

void mooring_barQuasiStatic::shape(lexer *p, ghostcell *pgc)
{
    buildLine(p, pgc);
    checkBottom(p, pgc);
}

void mooring_barQuasiStatic::checkBottom(lexer *p, ghostcell *pgc)
{
    // the free line leaves the anchor downwards: its lowest point is below the anchor, i.e. in the bed.
    // The catenary of mooring_Catenary has the bed at the anchor level; at f[0][2] = 0 it is the free
    // line, so the switch is continuous.
    const bool below = f[0][2] < 0.0;

    if(below && !seabed && p->mpirank == 0)
        cout << "Mooring line " << line << ": catenary on the bed" << endl;

    if(!below && seabed && p->mpirank == 0)
        cout << "Mooring line " << line << ": free bar line" << endl;

    seabed = below;

    if(seabed)
        pcatenary->getShape(p, pgc, x, y, z, T);
}
