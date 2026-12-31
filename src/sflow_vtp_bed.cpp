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

#include "sflow_vtp_bed.h"
#include "fdm2D.h"
#include "gcsl_yskip.h"
#include "ghostcell.h"
#include "lagoon_output.h"
#include "lexer.h"
#include "output_folder.h"
#include "sediment.h"
#include "vtp_piece_buffer.h"
#include <sstream>
#include <sys/stat.h>
#include <sys/types.h>

namespace {
lagoon_surface *lagoon_bed = nullptr;  // P 18
}

sflow_vtp_bed::sflow_vtp_bed(lexer *p)
{
    if(p->I40 == 0)
        printbedtime = 0.0;

    printbedcount = 0;
}

void sflow_vtp_bed::start(lexer *p, fdm2D *b, ghostcell *pgc, sediment *psed)
{
    // Print out based on iteration
    if((p->count % p->P181 == 0 && p->P182 < 0.0 && p->P10 > 0 && p->P181 > 0) || (p->count == 0 && p->P182 < 0.0))
    {
        if(bed_due(p, b, pgc))
            print2D(p, b, pgc, psed);
    }

    // Print out based on time
    if((p->simtime > printbedtime && p->P182 > 0.0 && p->P10 > 0) || (p->count == 0 && p->P182 > 0.0))
    {
        if(bed_due(p, b, pgc))
            print2D(p, b, pgc, psed);

        printbedtime += p->P182;
    }
}

// The LAGOON store alone (P 18 1, no VTP files): a piece of the bed only when the bed has changed since the last
// one written; LAGOON shows the last piece until the next. Without sediment transport that is one piece per run
// instead of one per output: building it took 40 % of the time of an output on the main thread. With VTP files
// (the series ParaView reads) every output as before.
bool sflow_vtp_bed::bed_due(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(lagoon_output::vtu_files(p))
        return true;

    double s1 = 0.0, s2 = 0.0;

    SLICELOOP4
    {
        s1 += b->bed(i, j);
        s2 += b->bed(i, j) * b->bed(i, j);
    }

    s1 = pgc->globalsum(s1);
    s2 = pgc->globalsum(s2);

    const bool due = bedfirst || s1 != bedsum1 || s2 != bedsum2;

    bedsum1 = s1;
    bedsum2 = s2;
    bedfirst = false;

    return due;
}

void sflow_vtp_bed::print_end(lexer *p, fdm2D *b, ghostcell *pgc, sediment *psed)
{
    if(p->P10 > 0 && (p->P181 > 0 || p->P182 > 0.0) && last_print != p->count)
        print2D(p, b, pgc, psed);
}

void sflow_vtp_bed::print2D(lexer *p, fdm2D *b, ghostcell *pgc, sediment *psed)
{
    last_print = p->count;

    int num = 0;
    if(p->P15 == 1)
        num = printbedcount;
    if(p->P15 == 2)
        num = p->count;

    const bool files = lagoon_output::vtu_files(p);  // P 18 1: the store instead (until it gives up)
    if(p->mpirank == 0 && files)
    {
        output_folder("./REEF3D_SFLOW_VTP_BED");  // the folder with the first file
        pvtp(p, psed, num);
    }

    pgc->gcsl_start4(p, b->depth, 50);
    pgc->gcsl_start4(p, b->bed, 50);
    pgc->gcsl_start4(p, b->test, 50);
    gcsl_yrows(p, b->depth);
    gcsl_yrows(p, b->bed);
    gcsl_yrows(p, b->test);

    // bednode upate: node (i,j) sits at XN[i+1],YN[j+1], i.e. it is shared by cells (i..i+1, j..j+1).
    // Average over the non-solid ones; outside-domain ghosts carry a negative flag, so domain edges
    // and corners fall out of the same rule and every rank computes the same value for a shared node.
    TPSLICELOOP
    {
        double sum = 0.0;
        int count = 0;

        for(int q = 0; q < 2; ++q)
            for(int r = 0; r < 2; ++r)
                if(p->flagslice4[(i + q - p->imin) * p->jmax + (j + r - p->jmin)] > 0)
                {
                    sum += b->bed(i + q, j + r);
                    ++count;
                }

        b->bednode(i, j) = (count > 0) ? sum / double(count) : 0.25 * (b->bed(i, j) + b->bed(i + 1, j) + b->bed(i, j + 1) + b->bed(i + 1, j + 1));
    }

    // offsets
    n = 0;
    offset[n] = 0;
    ++n;

    // Points
    offset[n] = offset[n - 1] + sizeof(float) * p->pointnum2D * 3 + sizeof(int);
    ++n;

    // velocity
    offset[n] = offset[n - 1] + sizeof(float) * p->pointnum2D * 3 + sizeof(int);
    ++n;

    // pressure
    offset[n] = offset[n - 1] + sizeof(float) * p->pointnum2D + sizeof(int);
    ++n;

    // elevation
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

    // test
    if(p->P23 == 1)
    {
        offset[n] = offset[n - 1] + sizeof(float) * p->pointnum2D + sizeof(int);
        ++n;
    }

    // Cells
    offset[n] = offset[n - 1] + sizeof(int) * p->polygon_sum * 3 + sizeof(int);
    ++n;
    offset[n] = offset[n - 1] + sizeof(int) * p->polygon_sum + sizeof(int);
    ++n;

    // Open File
    sprintf(name, "./REEF3D_SFLOW_VTP_BED/REEF3D-SFLOW-BED-%08i-%06i.vtp", num, p->mpirank + 1);
    // the piece in memory: lagoon_surface::piece writes the file where it is wanted (vtp_piece_buffer.h)
    std::ostringstream result(std::ios::out | std::ios::binary);
    vtp_piece_buffer bin;
    bin.s.reserve(size_t(p->pointnum2D) * 80);

    vtp3D::beginning(p, result, p->pointnum2D, 0, 0, 0, p->polygon_sum);

    n = 0;
    vtp3D::points(result, offset, n);

    result << "<PointData>\n";
    result << "<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"appended\" offset=\"" << offset[n] << "\"/>\n";
    ++n;
    result << "<DataArray type=\"Float32\" Name=\"pressure\" format=\"appended\" offset=\"" << offset[n] << "\"/>\n";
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
    if(p->P23 == 1)
    {
        result << "<DataArray type=\"Float32\" Name=\"test\" format=\"appended\" offset=\"" << offset[n] << "\"/>\n";
        ++n;
    }
    result << "</PointData>\n";

    vtp3D::polys(result, offset, n);

    vtp3D::ending(result);

    //----------------------------------------------------------------------------

    //  XYZ
    iin = sizeof(float) * p->pointnum2D * 3;
    bin.write((char *)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn = (p->geo_curv == 1) ? p->XN2D[p->nij(i + 1, j + 1)] : p->XN[IP1];
        bin.write((char *)&ffn, sizeof(float));

        ffn = (p->geo_curv == 1) ? p->YN2D[p->nij(i + 1, j + 1)] : p->YN[JP1];
        bin.write((char *)&ffn, sizeof(float));

        ffn = b->bednode(i, j);
        bin.write((char *)&ffn, sizeof(float));
    }

    //  Velocities
    iin = sizeof(float) * p->pointnum2D * 3;
    bin.write((char *)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn = float(p->sl_ipol1a(b->P));
        bin.write((char *)&ffn, sizeof(float));

        ffn = float(p->sl_ipol2a(b->Q));
        bin.write((char *)&ffn, sizeof(float));

        ffn = float(p->sl_ipol4(b->ws));
        bin.write((char *)&ffn, sizeof(float));
    }

    //  Pressure
    iin = sizeof(float) * p->pointnum2D;
    bin.write((char *)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn = float(p->sl_ipol4(b->press));
        bin.write((char *)&ffn, sizeof(float));
    }

    //  Elevation
    iin = sizeof(float) * p->pointnum2D;
    bin.write((char *)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn = float(p->sl_ipol4(b->bed));
        bin.write((char *)&ffn, sizeof(float));
    }

    //  sediment bedload
    if(p->P76 == 1)
    {
        std::ostringstream part(std::ios::out | std::ios::binary);
        psed->print_2D_bedload(p, pgc, part);
        bin.s += part.str();
    }

    //  sediment parameter 1
    if(p->P77 == 1)
    {
        std::ostringstream part(std::ios::out | std::ios::binary);
        psed->print_2D_parameter1(p, pgc, part);
        bin.s += part.str();
    }

    //  sediment parameter 2
    if(p->P78 == 1)
    {
        std::ostringstream part(std::ios::out | std::ios::binary);
        psed->print_2D_parameter2(p, pgc, part);
        bin.s += part.str();
    }

    //  bed shear stress
    if(p->P79 >= 1)
    {
        std::ostringstream part(std::ios::out | std::ios::binary);
        psed->print_2D_bedshear(p, pgc, part);
        bin.s += part.str();
    }

    //  Test
    if(p->P23 == 1)
    {
        iin = sizeof(float) * p->pointnum2D;
        bin.write((char *)&iin, sizeof(int));
        TPSLICELOOP
        {
            ffn = float(p->sl_ipol4(b->test));
            bin.write((char *)&ffn, sizeof(float));
        }
    }

    //  Connectivity
    iin = sizeof(int) * (p->polygon_sum) * 3;
    bin.write((char *)&iin, sizeof(int));
    SLICEBASELOOP
    {
        // Triangle 1
        iin = int(b->nodeval(i - 1, j - 1)) - 1;
        bin.write((char *)&iin, sizeof(int));

        iin = int(b->nodeval(i, j - 1)) - 1;
        bin.write((char *)&iin, sizeof(int));

        iin = int(b->nodeval(i, j)) - 1;
        bin.write((char *)&iin, sizeof(int));

        // Triangle 2
        iin = int(b->nodeval(i - 1, j - 1)) - 1;
        bin.write((char *)&iin, sizeof(int));

        iin = int(b->nodeval(i, j)) - 1;
        bin.write((char *)&iin, sizeof(int));

        iin = int(b->nodeval(i - 1, j)) - 1;
        bin.write((char *)&iin, sizeof(int));
    }

    //  Offset of Connectivity
    iin = sizeof(int) * (p->polygon_sum);
    bin.write((char *)&iin, sizeof(int));
    for(n = 0; n < p->polygon_sum; ++n)
    {
        iin = (n + 1) * 3;
        bin.write((char *)&iin, sizeof(int));
    }

    // the header, the binary part and the footer
    std::string piece = result.str();
    piece += bin.s;
    {
        std::ostringstream foot;
        vtp3D::footer(foot);
        piece += foot.str();
    }

    // P 18: the piece in the LAGOON store (P 18 1: instead of the file, P 18 2: as well)
    lagoon_surface::piece(p, pgc, lagoon_bed, "SFLOW", "bed", "REEF3D_SFLOW_VTP_BED", name, num, piece);

    // the store gave up at this output (its first, or a rank could not write): the piece is written,
    // and the parallel file now, after it
    if(p->mpirank == 0 && !files && lagoon_output::vtu_files(p))
    {
        output_folder("./REEF3D_SFLOW_VTP_BED");
        pvtp(p, psed, num);
    }

    ++printbedcount;
}
