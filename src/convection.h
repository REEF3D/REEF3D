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

#ifndef CONVECTION_H_
#define CONVECTION_H_

class lexer;
class fdm;
class fieldint;
class field;

using namespace std;

class convection
{
public:
    virtual ~convection() = default;


virtual void start(lexer*,fdm*,field&,int,field&,field&,field&)=0;

    // N 59 (godunov, godunov_device): the level set of the density at the start of the update (nullptr:
    // a->phi) and the time of the update (<= 0: dt); consistent(): the scheme carries the momentum with
    // the mass flux and takes these
    virtual void consistent_set(field*, double) {}
    virtual bool consistent() const {return false;}

};

#endif
