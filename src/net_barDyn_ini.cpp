/*--------------------------------------------------------------------
REEF3D
Copyright 2018-2026 Tobias Martin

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
Author: Tobias Martin
--------------------------------------------------------------------*/

#include"net_barDyn.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"	

void net_barDyn::initialize_cfd(lexer *p, fdm *a, ghostcell *pgc)
{    
    //- Initialise net model
    if (p->X320_type[nNet]==12)   
    {
        cyl_ini(p,pgc);
 
        buildNet_cyl(p); 
    }
    else if (p->X320_type[nNet]==13)   
    {
        wall_ini(p,pgc);
        
        buildNet_wall(p);    
    } 
    else if (p->X320_type[nNet]==14)   
    {
        cone_ini(p,pgc);
        
        buildNet_wall(p);    
    } 

    //- The stiffness of the bars, the knots' hydrodynamic forces
    twineStiffness(p);
    hydro_ = MatrixXd::Zero(nK,3);
    hydroMean_ = MatrixXd::Zero(nK,3);

    //- Initialise old variables   
    xnn_ = x_;    
    xn_ = x_;
    xdotnn_ = xdot_;    
    xdotn_ = xdot_;
    
    if (p->X325_dt==0.0)
    {   
        dtnn_ = p->dt;
        dtn_ = p->dt;
        dt_ = p->dt;
    }
    else
    {
        dtnn_ = p->X325_dt;
        dtn_ = p->X325_dt;
        dt_ = p->X325_dt;
    }
    t_net_n = 0.0;
    t_net = 0.0;

    //- Initialise printing
    printtime = 0.0;
    // a restart (I 45): no print at the start, the outputs continue from the checkpoint
    if(p->I45!=1)
    print(p);
    
    //- Update porous zone
    coupling_dlm_cfd(p,a,pgc);
}


void net_barDyn::initialize_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{    
    //- Initialise net model
    if (p->X320_type[nNet]==12)   
    {
        cyl_ini(p,pgc);
 
        buildNet_cyl(p); 
    }
    else if (p->X320_type[nNet]==13)   
    {
        wall_ini(p,pgc);
        
        buildNet_wall(p);    
    } 
    else if (p->X320_type[nNet]==14)   
    {
        cone_ini(p,pgc);
        
        buildNet_wall(p);    
    } 

    //- NHFLOW: the grid z-range (originz/endz) is the sigma box, not physical z.
    //  There is no vertical decomposition, so only x/y decide the owning rank.
    for (int qn = 0; qn < p->mpi_size; qn++)
    {
        zstart[qn] = -1.0e20;
        zend[qn]   =  1.0e20;
    }

    //- The stiffness of the bars, the knots' hydrodynamic forces
    twineStiffness(p);
    hydro_ = MatrixXd::Zero(nK,3);
    hydroMean_ = MatrixXd::Zero(nK,3);

    //- Initialise old variables   
    xnn_ = x_;    
    xn_ = x_;
    xdotnn_ = xdot_;    
    xdotn_ = xdot_;
    
    if (p->X325_dt==0.0)
    {   
        dtnn_ = p->dt;
        dtn_ = p->dt;
        dt_ = p->dt;
    }
    else
    {
        dtnn_ = p->X325_dt;
        dtn_ = p->X325_dt;
        dt_ = p->X325_dt;
    }
    t_net_n = 0.0;
    t_net = 0.0;

    //- Initialise printing
    printtime = 0.0;
    // a restart (I 45): no print at the start, the outputs continue from the checkpoint
    if(p->I45!=1)
    print(p);
    
    //- Update porous zone
    coupling_dlm_nhflow(p,d,pgc);
}


// X 326 1: a bar of the net stands for the twines of its share of the meshes, n = A_mesh/(l0 l_c) (A_mesh the mean area
// of a mesh at the start, l0 the length of the bar, l_c the length of a twine, X 321 lambda): along the height of a
// cylinder ad/l_c twines side by side, around it al/l_c. Its elastic law is that of one twine times n (it was that of
// one twine: a bar of 50 twines then stretched as one, 8.5 % under 900 kg of sinkers in water)
void net_barDyn::twineStiffness(lexer *p)
{
    C1b_ = VectorXd::Constant(nf, C1_);
    C2b_ = VectorXd::Constant(nf, C2_);

    if (p->X326 != 1 || meshID.size() == 0 || l_c <= 0.0)
    return;

    double A = 0.0;
    for (size_t m = 0; m < meshID.size(); m++)
    {
        // the corners: the left bar (0 top, 1 bottom) and the right bar (2 top, 3 bottom); the diagonals 0-3 and 1-2
        const Vector3d d1 = x0_.row(meshID[m][3]) - x0_.row(meshID[m][0]);
        const Vector3d d2 = x0_.row(meshID[m][2]) - x0_.row(meshID[m][1]);
        A += 0.5*d1.cross(d2).norm();
    }
    A /= double(meshID.size());

    double nmin = 1.0e20, nmax = 0.0;
    for (int b = 0; b < nf; b++)
    {
        const double lb = (x0_.row(Ni[b]) - x0_.row(Pi[b])).norm();
        const double n = (lb > 1.0e-12) ? std::max(1.0, A/(lb*l_c)) : 1.0;
        C1b_(b) = n*C1_;
        C2b_(b) = n*C2_;
        nmin = std::min(nmin, n);
        nmax = std::max(nmax, n);
    }

    if (p->mpirank==0)
    cout<<"dynamic net "<<nNet<<": the bars stand for "<<nmin<<" to "<<nmax<<" twines (X 326 1)"<<endl;
}
