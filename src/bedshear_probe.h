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

#ifndef BEDSHEAR_PROBE_H_
#define BEDSHEAR_PROBE_H_

#include "boundarycheck.h"

#include <fstream>
#include <iostream>

class lexer;
class ghostcell;
class sediment;

using namespace std;

class bedshear_probe : public boundarycheck
{
public:
    bedshear_probe(lexer *, ghostcell *);
    virtual ~bedshear_probe();

    void bedshear_gauge(lexer *, ghostcell *, sediment *);

private:
    void ini_location(lexer *, ghostcell *);

    int *iloc, *jloc, *flag;
    double *bsg, *bsgx, *bsgy;
    int n;
    ofstream bsgout, bsgxout, bsgyout;
    void header(lexer *, ofstream &);
};

#endif
