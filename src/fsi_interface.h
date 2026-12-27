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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef FSI_INTERFACE_H_
#define FSI_INTERFACE_H_

class lexer;
class fdm;
class ghostcell;
class turbulence;
class field;

// flexible structures in the momentum steps of CFD (Z 10): forcing() is called in every stage with the velocities before
// the forcing and adds to the forces per mass fx, fy, fz; last: the last stage of the step. This class: no structures
class fsi
{
public:
    virtual ~fsi() = default;
    virtual void initialize(lexer*, fdm*, ghostcell*, turbulence*) {}
    virtual void forcing(lexer*, fdm*, ghostcell*, double /*alpha*/, field&, field&, field&, field&, field&, field&, bool /*last*/) {}
};

#endif
