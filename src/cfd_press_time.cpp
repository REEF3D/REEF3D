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

#include"cfd_press_time.h"
#include"lexer.h"

double cfd_press_lag(const lexer *p)
{
    const int n = p->N40;

    // VOF: the pressure of the surface at the end of the step
    if(p->F80>0)
    return 0.0;

    // PIC: the particles move in the stages of SSP-RK3 (F 76 1), otherwise after the momentum
    if(p->F81==1 || p->F81==2)
    return (p->F76==1 && (n==3 || n==13 || n==23)) ? 0.5 : 1.0;

    const bool surface = (p->F30>0);

    if(n==5)
    return surface ? 1.0 : 0.5;

    if(n==3 || n==23 || n==33 || n==6)
    return 0.5;

    // the level set before the momentum
    if(n==13)
    return surface ? 0.0 : 0.5;

    return 0.0;
}

namespace
{
double taken = 0.0;         // the step that was taken
int parts = 1;              // step_small: its number of small steps
int next_parts = 1;
}

void cfd_press_small(int n)
{
    next_parts = n;
}

void cfd_press_taken(double dt)
{
    taken = dt;
    parts = next_parts;
    next_parts = 1;
}

double cfd_press_part(const lexer *p, int lev)
{
    if(p->G7!=1)
    return 1.0;

    if(parts>1)
    return 1.0/double(parts);

    const double lag = cfd_press_lag(p);

    if(lev<=0 || lag<=0.0)
    return 1.0;

    return (lag - 0.5*(1.0-1.0/double(1<<lev)))/lag;
}

double cfd_press_time(const lexer *p, int lev)
{
    if(p->count==0)
    return p->simtime;

    return p->simtime - cfd_press_lag(p)*cfd_press_part(p,lev)*taken;
}

bool cfd_press_skip(const lexer *p)
{
    return p->count==0 && cfd_press_lag(p)>=1.0;
}
