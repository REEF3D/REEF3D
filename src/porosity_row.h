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

#ifndef POROSITY_ROW_H_
#define POROSITY_ROW_H_

// CPORval of looping.h (the inertia of a porous medium, B 260, B 266) for a row of cells, without a branch
struct porosity_row
{
    const double b260;
    const bool b266;

    template<class P> porosity_row(const P *p) : b260(p->B260), b266(p->B266==1) {}

    inline __attribute__((always_inline)) double operator()(const double por) const
    {
        const double f = b266 ? (1.0-por)/por : 1.0;
        const double v = 1.0/(1.0 + b260*f);
        return por<1.0 ? v : 1.0;
    }
};

#endif
