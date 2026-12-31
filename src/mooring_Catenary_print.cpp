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
#include "mooring_Catenary.h"
#include "output_folder.h"
#include "runlog.h"
#include <sys/stat.h>

void mooring_Catenary::print(lexer *p)
{
    int num = 0;

    if(p->P15 == 1)
        num = p->printcount_sixdof;

    if(p->P15 == 2)
        num = p->count;

    if(num < 0)
        num = 0;

    if(
        p->mpirank == 0 && (((p->count % p->P20 == 0) && p->P30 < 0.0) || (p->simtime > printtime && p->P30 > 0.0) || p->count == 0))
    {
        printtime += p->P30;

        sprintf(name, "%s_Mooring/REEF3D-Mooring-%08i-%06i.vtk", sixdof_output_dir(p), line, num);

        // Reconstruct line
        buildLine(p);

        // P 18: the line in the LAGOON store as well (lagoon_moorings); P 18 1: instead of the .vtk file
        lagoon_line_points k;
        for(int n = 0; n < H; ++n)
        {
            k.xyz.insert(k.xyz.end(), {float(x[n]), float(y[n]), float(z[n])});
            k.tension.push_back(float(T[n]));
        }
        for(int n = 0; n < H - 1; ++n)
            k.bars.insert(k.bars.end(), {n, n + 1});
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
            result << "POINTS " << H << " float" << endl;

            for(int n = 0; n < H; ++n)
            {
                result << x[n] << " " << y[n] << " " << z[n] << endl;
            }

            result << "\nLINES " << H - 1 << " " << (H - 1) * 3 << endl;

            for(int n = 0; n < (H - 1); ++n)
            {
                result << "2 " << n << " " << n + 1 << endl;
            }

            result << "\nPOINT_DATA " << H << endl;
            result << "SCALARS Tension float 1 \nLOOKUP_TABLE default" << endl;

            for(int n = 0; n < H; ++n)
            {
                result << T[n] << endl;
            }

            result.close();
            char sname[32];
            snprintf(sname, sizeof(sname), "mooring%i", line);
            if(p->plog)
                p->plog->written(p, num, sname, "mooring", name, 0);
        }

        eTout << p->simtime << " \t " << T[H - 1] << " \t " << T[0] << endl;
    }
}

void mooring_Catenary::buildLine(lexer *p)
{
    double d_xy, dl, segLen, alpha;

    lms = L - FV / w;
    segLen = L / (H - 1);
    alpha = atan(dy / dx);

    for(int cnt = 0; cnt < H; cnt++)
    {
        if(segLen * cnt <= lms)
        {
            z[cnt] = p->X311_zs[line];
            T[cnt] = fabs(FH);

            d_xy = segLen * cnt * (1.0 + FH / EA);

            if(dx > 0)
            {
                x[cnt] = p->X311_xs[line] + d_xy * cos(alpha);
            }
            else
            {
                x[cnt] = p->X311_xs[line] - d_xy * cos(alpha);
            }

            if(dy > 0)
            {
                y[cnt] = p->X311_ys[line] + d_xy * fabs(sin(alpha));
            }
            else
            {
                y[cnt] = p->X311_ys[line] - d_xy * fabs(sin(alpha));
            }
        }
        else
        {
            z[cnt] = p->X311_zs[line] + FH / w * (sqrt(1 + (w * (segLen * cnt - lms) / FH) * (w * (segLen * cnt - lms) / FH)) - 1) + w * (segLen * cnt - lms) * (segLen * cnt - lms) / (2 * EA);

            T[cnt] = sqrt(FH * FH + (w * (segLen * cnt - lms)) * (w * (segLen * cnt - lms)));

            d_xy = FH / w * log(w * (segLen * cnt - lms) / FH + sqrt(1 + (w * (segLen * cnt - lms) / FH) * (w * (segLen * cnt - lms) / FH))) + FH * segLen * cnt / EA;

            if(dx > 0)
            {
                x[cnt] = p->X311_xs[line] + lms * cos(alpha) + d_xy * cos(alpha);
            }
            else
            {
                x[cnt] = p->X311_xs[line] - lms * cos(alpha) - d_xy * cos(alpha);
            }

            if(dy > 0)
            {
                y[cnt] = p->X311_ys[line] + lms * fabs(sin(alpha)) + d_xy * fabs(sin(alpha));
            }
            else
            {
                y[cnt] = p->X311_ys[line] - lms * fabs(sin(alpha)) - d_xy * fabs(sin(alpha));
            }
        }
    }
}
