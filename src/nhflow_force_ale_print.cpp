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

#include"nhflow_force_ale.h"
#include"lexer.h"
#include"reefckpt.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include<sys/stat.h>
#include<sys/types.h>

void nhflow_force_ale::print_force_ale(lexer* p, fdm_nhf *d, ghostcell *pgc)
{
    // write to force file
    fout<<p->count<<" \t "<<setprecision(9)<<p->simtime<<" \t "<<Fx<<" \t "<<Fy<<" \t "<<Mx<<" \t "<<My<<endl;
}

void nhflow_force_ale::print_ini(lexer* p, fdm_nhf *d, ghostcell *pgc)
{
    // Create Folder
	if(p->mpirank==0)
	mkdir("./REEF3D_NHFLOW_Force_ALE",0777);
	
    if(p->mpirank==0)
    {
        // open force_ale file
        sprintf(name,"./REEF3D_NHFLOW_Force_ALE/REEF3D_NHFLOW_ALE_Force-%i.dat",ID+1);
        
        const bool head = reefckpt_open(fout,name,p->I45);   // I 45: continued
    
    if(!head)
    return;

        fout<<"x \t y \t Cd \t Cm"<<endl;

        fout<<p->Xout(p->P85_x[ID],p->P85_y[ID])<<" \t "<<p->Yout(p->P85_x[ID],p->P85_y[ID])<<" \t "<<p->P85_cd[ID]<<" \t "<<p->P85_cm[ID] <<endl;
        fout<<endl<<endl;
     
        fout<<"it \t time \t Fx \t Fy \t Mx \t My ";

        fout<<endl;
	}
}
