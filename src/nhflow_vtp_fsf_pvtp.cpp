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

#include "fdm_nhf.h"
#include "lexer.h"
#include "met_forcing.h"
#include "nhflow_turbulence.h"
#include "nhflow_vtp_fsf.h"
#include "runlog.h"
#include "slide2D.h"

void nhflow_vtp_fsf::pvtp(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_turbulence *pnhfturb, int num)
{
    sprintf(name, "./REEF3D_NHFLOW_VTP_FSF/REEF3D-NHFLOW-FSF-%08i.pvtp", num);

    ofstream result;
    result.open(name);

    vtp3D::beginningParallel(p, result);

    vtp3D::pointsParallel(result);

    result << "<PPointData>\n";
    result << "<PDataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\"/>\n";
    result << "<PDataArray type=\"Float32\" Name=\"eta\"/>\n";
    result << "<PDataArray type=\"Float32\" Name=\"WL\"/>\n";
    result << "<PDataArray type=\"Float32\" Name=\"breaking\"/>\n";
    result << "<PDataArray type=\"Float32\" Name=\"coastline\"/>\n";
    result << "<PDataArray type=\"Float32\" Name=\"wetdry\"/>\n";
    if(p->P23 == 1)
        result << "<PDataArray type=\"Float32\" Name=\"test\"/>\n";
    if(p->P28 == 1)
        result << "<PDataArray type=\"Float32\" Name=\"fb\"/>\n";
    if(p->P110 == 1)
        result << "<PDataArray type=\"Float32\" Name=\"Hs\"/>\n";
    if(p->P131 == 1)
        result << "<PDataArray type=\"Float32\" Name=\"wetdry_max\"/>\n";
    if(p->P112 > 0)
    {
        result << "<PDataArray type=\"Float32\" Name=\"max_eta\"/>\n";
        result << "<PDataArray type=\"Float32\" Name=\"time_max_eta\"/>\n";
        result << "<PDataArray type=\"Float32\" Name=\"max_depth\"/>\n";
        result << "<PDataArray type=\"Float32\" Name=\"max_speed\"/>\n";
    }
    if(d->met != nullptr)
        d->met->name_pvtp(result);
    if(d->slide != nullptr)
        slide2D::name_pvtp(result);
    pnhfturb->name_pvtp(p, d, pgc, result);
    result << "</PPointData>\n";

    char pname[200];
    for(n = 0; n < p->M10; ++n)
    {
        sprintf(pname, "REEF3D-NHFLOW-FSF-%08i-%06i.vtp", num, n + 1);
        result << "<Piece Source=\"" << pname << "\"/>\n";
    }

    vtp3D::endingParallel(result);

    result.close();
    if(p->plog)
        p->plog->written(p, num, "fsf", "free_surface", name, p->M10);
}

void nhflow_vtp_fsf::pvtp_avg(lexer *p, int num)
{
    snprintf(name, sizeof(name), "./REEF3D_NHFLOW_VTP_TIME_AVG_FSF/REEF3D-NHFLOW-FSF-TIMEAVG-%08i.pvtp", num);

    ofstream result;
    result.open(name);

    vtp3D::beginningParallel(p, result);
    vtp3D::pointsParallel(result);

    result << "<PPointData>\n";
    result << "<PDataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\"/>\n";
    result << "<PDataArray type=\"Float32\" Name=\"eta\"/>\n";
    result << "<PDataArray type=\"Float32\" Name=\"WL\"/>\n";
    result << "</PPointData>\n";

    char pname[200];
    for(n = 0; n < p->M10; ++n)
    {
        sprintf(pname, "REEF3D-NHFLOW-FSF-TIMEAVG-%08i-%06i.vtp", num, n + 1);
        result << "<Piece Source=\"" << pname << "\"/>\n";
    }

    vtp3D::endingParallel(result);
    result.close();
    if(p->plog)
        p->plog->written(p, num, "fsf_timeavg", "free_surface_mean", name, p->M10);
}
