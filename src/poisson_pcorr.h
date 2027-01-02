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

#ifndef POISSON_PCORR_H_
#define POISSON_PCORR_H_

#include"poisson.h"
#include"increment.h"
#include<vector>

class heat;
class concentration;
class density;
class face_density;

using namespace std;

class poisson_pcorr final : public poisson, public increment
{

public:

	poisson_pcorr (lexer*, heat*&, concentration*&);
	virtual ~poisson_pcorr();

	void start(lexer *,fdm*,field&) override final;

private:

	int n;
    int nregions=0;            // closed regions without a pressure level of their own, last solve (poisson_regions.h)
    int nregsaid=0;            // lines of the log about them

    std::vector<int> noflux;   // per cell: bit (cs-1) set for a no-flux face on side cs (bc_noflux.h)
    std::vector<int> outlet;   // per cell: bit (cs-1) set for a patch outlet face on side cs
    
    density *pd;

    // by columns (poisson_pcorr_rows.cpp)
    void matrix_rows(lexer*,fdm*,const face_density&);
    void edge_cells(lexer*);
    struct edge_cell {int i,j,k,n;};
    std::vector<edge_cell> edge;
    std::vector<int> mark;
    std::vector<double> mrow;
};


#endif



