/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs
 * 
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

#ifndef REINI_H_
#define REINI_H_

class fdm;
class lexer;
class ghostcell;
class ioflow;
class field;
class vec;

using namespace std;

class reini
{
public:
    virtual ~reini() = default;


	virtual void start(fdm*,lexer*,field&,ghostcell*,ioflow*)=0;

	// the next start goes on with the reinitialisation of the last one (the patches of the mesh refinement
	// run it one iteration at a time)
	virtual void resume() {}
};

#endif
