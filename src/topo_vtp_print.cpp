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

#include "fdm.h"
#include "ghostcell.h"
#include "lagoon_output.h"
#include "lexer.h"
#include "output_folder.h"
#include "sediment.h"
#include "topo_vtp.h"
#include <sstream>
#include <string>

namespace {
lagoon_surface *lagoon_bed = nullptr;  // P 18
}

void topo_vtp::print(lexer *p, fdm *a, ghostcell *pgc, sediment *psed)
{
    int num = 0;
    if(p->P15 == 1)
        num = topoprintcount;
    else if(p->P15 == 2)
        num = p->count;

    const bool files = lagoon_output::vtu_files(p);  // P 18 1: the store instead (until it gives up)
    if(p->mpirank == 0 && files)
    {
        output_folder("./REEF3D_CFD_Topo");  // the folder with the first file
        pvtp(p, psed, num);
    }

    //---------------------------------------------
    n = 0;
    offset[n] = 0;
    ++n;
    // Points
    offset[n] = offset[n - 1] + sizeof(float) * p->pointnum2D * 3 + sizeof(int);
    ++n;

    // Velocity
    offset[n] = offset[n - 1] + sizeof(float) * p->pointnum2D * 3 + sizeof(int);
    ++n;
    // Elevation
    offset[n] = offset[n - 1] + sizeof(float) * p->pointnum2D + sizeof(int);
    ++n;

    // sediment bedlaod
    if(p->P76 == 1)
        psed->offset_ParaView_2D_bedload(p, offset, n);

    // sediment parameters 1
    if(p->P77 == 1)
        psed->offset_ParaView_2D_parameter1(p, offset, n);

    // sediment parameters 2
    if(p->P78 == 1)
        psed->offset_ParaView_2D_parameter2(p, offset, n);

    // bed shear stress
    if(p->P79 >= 1)
        psed->offset_ParaView_2D_bedshear(p, offset, n);

    // End Data

    offset[n] = offset[n - 1] + sizeof(int) * polygon_sum * 3 + sizeof(int);
    ++n;
    offset[n] = offset[n - 1] + sizeof(int) * polygon_sum + sizeof(int);
    ++n;
    //---------------------------------------------

    sprintf(name, "./REEF3D_CFD_Topo/REEF3D-CFD-Topo-%08i-%06i.vtp", num, p->mpirank + 1);

    // the piece in memory: lagoon_surface::piece writes the file where it is wanted
    // (P 18 1: no file, so no folder, when the store takes it)
    std::ostringstream result(std::ios::out | std::ios::binary);

    vtp3D::beginning(p, result, p->pointnum2D, 0, 0, 0, polygon_sum);

    n = 0;
    vtp3D::points(result, offset, n);

    result << "<PointData>\n";
    result << "<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"appended\" offset=\"" << offset[n] << "\"/>\n";
    ++n;
    result << "<DataArray type=\"Float32\" Name=\"elevation\" format=\"appended\" offset=\"" << offset[n] << "\"/>\n";
    ++n;

    if(p->P76 == 1)
        psed->name_ParaView_bedload(p, result, offset, n);

    if(p->P77 == 1)
        psed->name_ParaView_parameter1(p, result, offset, n);

    if(p->P78 == 1)
        psed->name_ParaView_parameter2(p, result, offset, n);
    if(p->P79 >= 1)
        psed->name_ParaView_bedshear(p, result, offset, n);
    result << "</PointData>\n";

    vtp3D::polys(result, offset, n);

    vtp3D::ending(result);

    //----------------------------------------------------------------------------

    //  XYZ
    iin = sizeof(float) * p->pointnum2D * 3;
    result.write((char *)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn = p->XN[IP1];
        result.write((char *)&ffn, sizeof(float));

        ffn = p->YN[JP1];
        result.write((char *)&ffn, sizeof(float));

        ffn = p->sl_ipol4(a->bed);
        result.write((char *)&ffn, sizeof(float));
    }

    //  Velocities
    iin = sizeof(float) * p->pointnum2D * 3;
    result.write((char *)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn = float(p->sl_ipol1a(a->P));
        result.write((char *)&ffn, sizeof(float));

        ffn = float(p->sl_ipol2a(a->Q));
        result.write((char *)&ffn, sizeof(float));

        ffn = 0.0;
        result.write((char *)&ffn, sizeof(float));
    }

    //  Elevation
    iin = sizeof(float) * p->pointnum2D;
    result.write((char *)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn = float(p->sl_ipol4(a->bed));
        result.write((char *)&ffn, sizeof(float));
    }

    //  sediment bedload
    if(p->P76 == 1)
        psed->print_2D_bedload(p, pgc, result);

    //  sediment parameter 1
    if(p->P77 == 1)
        psed->print_2D_parameter1(p, pgc, result);

    //  sediment parameter 2
    if(p->P78 == 1)
        psed->print_2D_parameter2(p, pgc, result);

    //  bed shear stress
    if(p->P79 >= 1)
        psed->print_2D_bedshear(p, pgc, result);

    //  Connectivity
    iin = sizeof(int) * polygon_sum * 3;
    result.write((char *)&iin, sizeof(int));
    SLICEBASELOOP
    {
        // Triangle 1
        iin = int(a->nodeval2D(i - 1, j - 1)) - 1;
        result.write((char *)&iin, sizeof(int));

        iin = int(a->nodeval2D(i, j - 1)) - 1;
        result.write((char *)&iin, sizeof(int));

        iin = int(a->nodeval2D(i, j)) - 1;
        result.write((char *)&iin, sizeof(int));

        // Triangle 2
        iin = int(a->nodeval2D(i - 1, j - 1)) - 1;
        result.write((char *)&iin, sizeof(int));

        iin = int(a->nodeval2D(i, j)) - 1;
        result.write((char *)&iin, sizeof(int));

        iin = int(a->nodeval2D(i - 1, j)) - 1;
        result.write((char *)&iin, sizeof(int));
    }

    // Offset of Connectivity
    iin = sizeof(int) * polygon_sum;
    result.write((char *)&iin, sizeof(int));
    for(n = 0; n < polygon_sum; ++n)
    {
        iin = (n + 1) * 3;
        result.write((char *)&iin, sizeof(int));
    }

    vtp3D::footer(result);

    // P 18: the piece in the LAGOON store (P 18 1: instead of the file, P 18 2: as well)
    std::string piece = result.str();
    lagoon_surface::piece(p, pgc, lagoon_bed, "CFD", "bed", "REEF3D_CFD_Topo", name, num, piece);

    // the store gave up at this output (its first, or a rank could not write): the piece is written,
    // and the parallel file now, after it
    if(p->mpirank == 0 && !files && lagoon_output::vtu_files(p))
    {
        output_folder("./REEF3D_CFD_Topo");
        pvtp(p, psed, num);
    }
}
