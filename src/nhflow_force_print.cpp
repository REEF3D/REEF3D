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

#include"nhflow_force.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include<sys/stat.h>
#include<sys/types.h>

void nhflow_force::print_force(lexer* p, fdm_nhf *d, ghostcell *pgc)
{
    // write to surf file
    fout<<p->count<<"\t";
    fout<<setprecision(9)<<p->simtime<<"\t";
    fout<<Fx<<" \t ";
    fout<<Fy<<" \t ";
	fout<<Fz<<" \t ";
    
    fout<<Fxv<<" \t ";
    fout<<Fyv<<" \t ";
	fout<<Fzv;
    
    // rod trees: the loads through the roots in the box and the total load
    if(p->Z20>0)
    {
    fout<<" \t "<<Fxr<<" \t ";
    fout<<Fyr<<" \t ";
	fout<<Fzr<<" \t ";
    
    fout<<Fx+Fxr<<" \t ";
    fout<<Fy+Fyr<<" \t ";
	fout<<Fz+Fzr;
    }

    fout<<endl;
}

void nhflow_force::print_ini(lexer* p, fdm_nhf *d, ghostcell *pgc)
{
    // Create Folder
	if(p->mpirank==0)
	mkdir("./REEF3D_NHFLOW_Force",0777);
	
    if(p->mpirank==0)
    {
    // open force surf file
	sprintf(name,"./REEF3D_NHFLOW_Force/REEF3D_NHFLOW_Force-%i.dat",ID+1);
	
	if(reefckpt_open(fout,name,p->I45))   // I 45: continued
	{
    fout<<"x_start xend     y_start y_end     z_start z_end"<<endl;

    fout<<p->Xout(p->P81_xs[ID],p->P81_ys[ID])<<" "<<p->Xout(p->P81_xe[ID],p->P81_xe[ID])<<" . "<<p->Yout(p->P81_xs[ID],p->P81_ys[ID])<<" "<<p->Yout(p->P81_xe[ID],p->P81_ye[ID])<<" . "<<p->P81_zs[ID]<<" "<<p->P81_ze[ID]<<endl;
    fout<<endl<<endl;
    
    // Fx, Fy, Fz: pressure + wall shear on the solid surface; Fx_visc ..: the wall shear part;
    // with rod trees (Z 20): Fx_rod ..: the loads of the colonies rooted in the box, Fx_tot = Fx + Fx_rod
    fout<<"it \t time \t Fx \t Fy \t Fz \t Fx_visc \t Fy_visc \t Fz_visc ";
    
    if(p->Z20>0)
    fout<<"\t Fx_rod \t Fy_rod \t Fz_rod \t Fx_tot \t Fy_tot \t Fz_tot ";

    fout<<endl;
	}
	}
}
