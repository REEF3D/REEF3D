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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef KOMEGA_FUNC_H_
#define KOMEGA_FUNC_H_

#include"rans_io.h"
#include"komega_bc.h"
#include"ghostcell.h"
#include"vrans.h"

using namespace std;

class komega_func : public rans_io, public komega_bc
{
public:
	komega_func(lexer *, fdm*, ghostcell*);
	virtual ~komega_func();
	void isource(lexer*,fdm*) override final;
	void jsource(lexer*,fdm*) override final;
	void ksource(lexer*,fdm*) override final;
	void kinsource(lexer*,fdm*,vrans*);
	void epssource(lexer*,fdm*,vrans*,field&);
	void epsfsf(lexer*,fdm*,ghostcell*,ioflow*);
	void eddyvisc(lexer*,fdm*,ghostcell*,vrans*);

	int count,q;
	double starttime;
    
private:
    // by columns (komega_rows.cpp)
    void eddyvisc_rows(lexer*,fdm*);
    void source_rows(lexer*,fdm*,bool);
    std::vector<double> rwork;

    double epsi;
	double dirac,dxm;
};

#endif
