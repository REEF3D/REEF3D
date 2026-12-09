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


// X 327 1: the points of the net as a sheet, at the knots' positions x_: on each mesh (meshID: 0 top left, 1 bottom
// left, 2 top right, 3 bottom right) n x n points at the centres of a regular split of its bilinear surface, n the
// longest side of the mesh over the grid's DXM (1 to 16), so that the points are no farther apart than the cells and
// their kernels (4 cells) overlap. Each point holds the bilinear weights of the 4 knots; sheetSum_ the sum of a
// knot's weights over all points.
void net_barDyn::sheetPoints(lexer *p)
{
    const int nm = int(meshID.size());
    std::vector<int> nsub(nm);
    int np = 0;
    
    for (int m = 0; m < nm; m++)
    {
        const Vector3d P0 = x_.row(meshID[m][0]), P1 = x_.row(meshID[m][1]), P2 = x_.row(meshID[m][2]), P3 = x_.row(meshID[m][3]);
        const double L = std::max(std::max((P1 - P0).norm(), (P3 - P2).norm()), std::max((P2 - P0).norm(), (P3 - P1).norm()));
        nsub[m] = std::max(1, std::min(16, int(ceil(L/std::max(p->DXM, 1.0e-12) - 1.0e-9))));
        np += nsub[m]*nsub[m];
    }
    
    sheetX_.resize(np, 3);
    sheetW_.resize(np, 4);
    sheetK_.resize(4*np);
    sheetSum_ = Eigen::VectorXd::Zero(nK);
    
    int q = 0;
    for (int m = 0; m < nm; m++)
    {
        const int n = nsub[m];
        
        for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
        {
            const double sl = (i + 0.5)/double(n), t = (j + 0.5)/double(n);
            const double w[4] = {(1.0 - sl)*(1.0 - t), (1.0 - sl)*t, sl*(1.0 - t), sl*t};
            
            sheetX_.row(q).setZero();
            for (int c = 0; c < 4; c++)
            {
                const int k = meshID[m][c];
                sheetX_.row(q) += w[c]*x_.row(k);
                sheetW_(q, c) = w[c];
                sheetK_[4*q + c] = k;
                sheetSum_(k) += w[c];
            }
            q++;
        }
    }
}

// X 327 1: the fluid velocity of each knot the mean over the sheet points around it, with its bilinear weights. Each
// rank samples the points in its part of the domain (sample: x, y, z -> u, v, w); the sums over all ranks. A knot
// without a sampled point (outside the domain) keeps the velocity at the knot.
void net_barDyn::sheetVelocity(lexer *p, ghostcell *pgc, const std::function<void(double,double,double,double*)> &sample)
{
    if (meshID.size() == 0)
    return;
    
    sheetPoints(p);
    
    std::vector<double> su(4*nK, 0.0);
    
    for (int q = 0; q < sheetX_.rows(); q++)
    {
        const double x = sheetX_(q,0), y = sheetX_(q,1), z = sheetX_(q,2);
        
        if (x >= xstart[p->mpirank] && x < xend[p->mpirank] && y >= ystart[p->mpirank] && y < yend[p->mpirank]
            && z >= zstart[p->mpirank] && z < zend[p->mpirank])
        {
            double u[3];
            sample(x, y, z, u);
            
            for (int c = 0; c < 4; c++)
            {
                const int k = sheetK_[4*q + c];
                const double w = sheetW_(q, c);
                su[4*k] += w*u[0];
                su[4*k + 1] += w*u[1];
                su[4*k + 2] += w*u[2];
                su[4*k + 3] += w;
            }
        }
    }
    
    MPI_Allreduce(MPI_IN_PLACE, su.data(), 4*nK, MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);
    
    for (int k = 0; k < nK; k++)
    if (su[4*k + 3] > 0.0)
    for (int c = 0; c < 3; c++)
    coupledField[k][c] = su[4*k + c]/su[4*k + 3] + 1.0e-10;
}

// X 327 1: the force on the fluid at the sheet points: each knot's mean hydrodynamic force over the step (hydroMean_),
// over its density, shared out over the points of its meshes with its weights (the sum of a knot's shares is its
// force). The same on all ranks.
void net_barDyn::sheetForces(lexer *p)
{
    sheetPoints(p);
    
    const int k0 = nfK[0][0];
    const int np = int(sheetX_.rows());
    
    lagrangePoints.resize(np);
    lagrangeForces.resize(np);
    
    for (int q = 0; q < np; q++)
    {
        Vector3d f = Vector3d::Zero();
        
        for (int c = 0; c < 4; c++)
        {
            const int k = sheetK_[4*q + c];
            
            if (k >= k0 && sheetSum_(k) > 0.0)
            {
                const double rho = coupledField[k][3] > 0.0 ? coupledField[k][3] : p->W1;
                f += (sheetW_(q, c)/sheetSum_(k))*hydroMean_.row(k).transpose()/rho;
            }
        }
        
        lagrangePoints[q] = sheetX_.row(q).transpose();
        lagrangeForces[q] = f;
    }
}

