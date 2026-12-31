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

#ifndef ROUGHNESS_H_
#define ROUGHNESS_H_

#include "increment.h"

class fdm;
class lexer;
class ghostcell;
class slice;

using namespace std;

class roughness : virtual public increment
{
public:
    roughness(lexer *);
    virtual ~roughness();

    double ks_val(lexer *, fdm *, int, int, int, int, int);

    // grain roughness of a sediment bed per bed column where it is not S 21 S 20 everywhere: the mixture with
    // S 56 > 0 (ks = S 21 times d50, dm or d90 of the bed surface). Set by the sediment model (Eulerian mixture,
    // CPM), read by the wall laws of the fluid at the bed (S 28 1), so that the fluid and the bed shear stress
    // of the sediment see the same bed
    inline static slice *bed_ks = nullptr;

private:
    double ks;
};

#endif

