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

#include<sys/stat.h>
#include<iostream>
#include<fstream>
#include"6DOF_obj.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"output_folder.h"

void sixdof_obj::print_stl(lexer *p, ghostcell *pgc)
{
    double t = 0.0;
    const int due = outputs_due(p,t);

    if(p->mpirank==0)
    for(int m=0; m<due; ++m)
    write_stl(p,t);
}

void sixdof_obj::write_stl(lexer *p, double t)
{
    int num=0;
    
    if(p->P15==1)
    num = p->printcount_sixdof;

    if(p->P15==2)
    num = p->count;
    
    if(num<0)
    num=0;

    print_lines(p,num,t);

    {
        char path[300];
        
        if(p->A10==2)
        sprintf(path,"./REEF3D_SFLOW_6DOF_STL/REEF3D-6DOF-%i-%06i.stl",n6DOF,num);
        
        if((p->A10==5||p->A10==3))
        sprintf(path,(p->A10==3?"./REEF3D_FNPF_6DOF_STL/REEF3D-6DOF-%i-%06i.stl":"./REEF3D_NHFLOW_6DOF_STL/REEF3D-6DOF-%i-%06i.stl"),n6DOF,num);
        
        if(p->A10==6)
        sprintf(path,"./REEF3D_CFD_6DOF_STL/REEF3D-6DOF-%i-%06i.stl",n6DOF,num);


        output_folder_of(path);  // REEF3D_<solver>_6DOF_STL with the first STL file (X 50 2)
        ofstream result;
        result.open(path, ios::binary);

        
        result<<"solid"<<" "<<"ascii"<<endl;
        
        double zero=0.0;
        
        for(n=0; n<tricount; ++n)
        {
        result<<" facet normal "<<zero<<" "<<zero<<" "<<zero<<endl;
        result<<"  outer loop"<<endl;
        result<<"   vertex "<<tri_x[n][0]<<" "<<tri_y[n][0]<<" "<<tri_z[n][0]<<endl;
        result<<"   vertex "<<tri_x[n][1]<<" "<<tri_y[n][1]<<" "<<tri_z[n][1]<<endl;
        result<<"   vertex "<<tri_x[n][2]<<" "<<tri_y[n][2]<<" "<<tri_z[n][2]<<endl;
        result<<"  endloop"<<endl;
        result<<" endfacet"<<endl;
        }
        
        result<<"endsolid"<<endl;
        

        result.close();

        ++p->printcount_sixdof;	
    }
}


