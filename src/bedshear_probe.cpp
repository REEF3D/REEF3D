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

#include "bedshear_probe.h"
#include "ghostcell.h"
#include "lexer.h"
#include "reefckpt.h"
#include "sediment.h"
#include <stdio.h>
#include <sys/stat.h>
#include <sys/types.h>

bedshear_probe::bedshear_probe(lexer *p, ghostcell *pgc)
{
    p->Iarray(iloc, p->P125);
    p->Iarray(jloc, p->P125);
    p->Iarray(flag, p->P125);
    p->Darray(bsg, p->P125);
    p->Darray(bsgx, p->P125);
    p->Darray(bsgy, p->P125);

    // Create Folder
    // Create Folder
    if(p->mpirank == 0 && p->A10 == 2)
        mkdir("./REEF3D_SFLOW_Sediment", 0777);

    if(p->mpirank == 0 && p->A10 == 5)
        mkdir("./REEF3D_NHFLOW_Sediment", 0777);

    if(p->mpirank == 0 && p->A10 == 6)
        mkdir("./REEF3D_CFD_Sediment", 0777);

    if(p->mpirank == 0 && p->P125 > 0)
    {
        // open file
        // a restart (I 45): continued from the checkpoint
        const char *name = p->A10 == 2 ? "./REEF3D_SFLOW_Sediment/REEF3D-SFLOW-Sediment-Bedshear.dat"
                                       : (p->A10 == 5 ? "./REEF3D_NHFLOW_Sediment/REEF3D-NHFLOW-Sediment-Bedshear.dat" : "./REEF3D_CFD_Sediment/REEF3D-CFD-Sediment-Bedshear.dat");
        if(reefckpt_open(bsgout, name, p->I45))
            header(p, bsgout);

        // signed components tau_x, tau_y of the same bed shear stress (direction of the velocity of the S 16 option);
        // NHFLOW only (A 10 5): the CFD and SFLOW bed shear stress do not fill them
        if(p->A10 == 5)
        {
            const string base = string(name).substr(0, string(name).size() - 4);
            if(reefckpt_open(bsgxout, (base + "-X.dat").c_str(), p->I45))
                header(p, bsgxout);
            if(reefckpt_open(bsgyout, (base + "-Y.dat").c_str(), p->I45))
                header(p, bsgyout);
        }
    }

    ini_location(p, pgc);
}

bedshear_probe::~bedshear_probe()
{
    bsgout.close();
    bsgxout.close();
    bsgyout.close();
}

void bedshear_probe::header(lexer *p, ofstream &out)
{
    out << "number of gauges:  " << p->P125 << endl
        << endl;
    out << "x_coord     y_coord" << endl;
    for(n = 0; n < p->P125; ++n)
        out << n + 1 << "\t " << p->P125_x[n] << "\t " << p->P125_y[n] << endl;

    out << endl
        << endl;

    out << "time";
    for(n = 0; n < p->P125; ++n)
        out << "\t P" << n + 1;

    out << endl
        << endl;
}

void bedshear_probe::bedshear_gauge(lexer *p, ghostcell *pgc, sediment *psed)
{
    for(n = 0; n < p->P125; ++n)
    {
        bsg[n] = -1.0e20;
        bsgx[n] = -1.0e20;
        bsgy[n] = -1.0e20;
    }

    for(n = 0; n < p->P125; ++n)
        if(flag[n] > 0)
        {

            i = iloc[n];
            j = jloc[n];
            bsg[n] = psed->bedshear_point(p, pgc);
            bsgx[n] = psed->bedshear_point_x(p, pgc);
            bsgy[n] = psed->bedshear_point_y(p, pgc);
        }

    for(n = 0; n < p->P125; ++n)
    {
        bsg[n] = pgc->globalmax(bsg[n]);
        bsgx[n] = pgc->globalmax(bsgx[n]);  // the owning rank holds the value, the others -1e20: signed values pass
        bsgy[n] = pgc->globalmax(bsgy[n]);
    }

    // write to file
    if(p->mpirank == 0)
    {
        bsgout << p->sedtime << "\t ";
        for(n = 0; n < p->P125; ++n)
            bsgout << bsg[n] << "  \t  ";
        bsgout << endl;

        if(p->A10 == 5)
        {
            bsgxout << p->sedtime << "\t ";
            for(n = 0; n < p->P125; ++n)
                bsgxout << bsgx[n] << "  \t  ";
            bsgxout << endl;

            bsgyout << p->sedtime << "\t ";
            for(n = 0; n < p->P125; ++n)
                bsgyout << bsgy[n] << "  \t  ";
            bsgyout << endl;
        }
    }
}

void bedshear_probe::ini_location(lexer *p, ghostcell *pgc)
{
    int check;

    for(n = 0; n < p->P125; ++n)
    {
        iloc[n] = p->posc_i(p->P125_x[n]);

        if(p->j_dir == 0)
            jloc[n] = 0;

        if(p->j_dir == 1)
            jloc[n] = p->posc_j(p->P125_y[n]);

        check = ij_boundcheck(p, iloc[n], jloc[n], 0);

        if(check == 1)
            flag[n] = 1;
    }
}
