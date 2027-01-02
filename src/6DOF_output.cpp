/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"6DOF_output.h"
#include"lexer.h"

int sixdof_outputs_due(lexer *p, bool surface, bool start, double t, double &next, double *nextT, double *nextF)
{
    const int every = surface ? p->P181 : p->P20;
    const double interval = surface ? p->P182 : p->P30;
    const int windows = surface ? p->P185 : p->P35;
    const double *ts = surface ? p->P185_ts : p->P35_ts;
    const double *te = surface ? p->P185_te : p->P35_te;
    const double *dt = surface ? p->P185_dt : p->P35_dt;
    double *nextw = surface ? nextF : nextT;
    int n = 0;

    if(interval<0.0 && every!=0 && (start || p->count%every==0) && (every>0 || windows==0))
    ++n;

    if(interval>0.0 && (start || t>next))
    {
        ++n;
        next += interval;
    }

    for(int q=0; q<windows; ++q)
    if(t>nextw[q] && t>=ts[q] && t<=te[q]+0.5*dt[q])
    {
        ++n;
        nextw[q] += dt[q];
    }

    return n;
}
