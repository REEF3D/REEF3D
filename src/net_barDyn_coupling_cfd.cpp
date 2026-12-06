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
Authors: Tobias Martin, Hans Bihs
--------------------------------------------------------------------*/

#include"net_barDyn.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include<vector>

void net_barDyn::coupling_dlm_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    //- Coupling to collar  
    collarPoints.resize(0);
    collarVel.resize(0);

    for (int knotI = 0; knotI < nbK; knotI++)
    {
        const Eigen::Vector3d& coordI = x_.row(knotI);
        
        if 
        (
            coordI(0) >= xstart[p->mpirank] && coordI(0) < xend[p->mpirank] &&
            coordI(1) >= ystart[p->mpirank] && coordI(1) < yend[p->mpirank] &&
            coordI(2) >= zstart[p->mpirank] && coordI(2) < zend[p->mpirank]
        )
        {
            collarPoints.push_back(coordI);
            collarVel.push_back(xdot_.row(knotI));
        }
    }


    //- X 327 1, 2: the force on the fluid is the reaction of the hydrodynamic force on the knots (the drag and lift of
    //  their screens, the knots and the sinkers, net_barDyn::dragForce), the mean over the sub-steps of the last step,
    //  at the knots (w/o density, as below; the same on all ranks, no sum). With X 327 0 a second screen model on
    //  the triangles of the net, with the solidity of the undeformed net and the fluid velocity of the stage: its force
    //  was not that on the net (validation 41: 24.6 kN on the net, a wake as of much less).
    //- X 327 1: the same force spread over the net as a sheet (sheetForces: points on its meshes, the force of a knot
    //  shared out with its bilinear weights). At the knots alone (X 327 2) the force of a knot is a point load in the
    //  kernel of the grid (4 cells): once the cells are smaller than about a quarter of the knots' spacing the kernels
    //  no longer overlap, the fluid passes between the knots and each knot samples the deficit of its own load: the
    //  model cage of Lader & Enerhaug (2005) at 0.33 m/s took 57, 52 and 37 N on grids of 0.1, 0.075 and 0.05 m, as a
    //  sheet 57.8, 57.4 and 57.1 N. (The cylinder, the cone and the wall all have their meshes, meshID.)
    if (p->X327 == 1 && meshID.size() > 0)
    {
        sheetForces(p);
        return;
    }
    
    if (p->X327 >= 1)
    {
        const int k0 = nfK[0][0];      // the inner knots (those with a hydrodynamic force, dragForce)
        
        lagrangePoints.resize(nK - k0);
        lagrangeForces.resize(nK - k0);
        
        for (int knotI = k0; knotI < nK; knotI++)
        {
            const double rho = coupledField[knotI][3] > 0.0 ? coupledField[knotI][3] : p->W1;
            
            lagrangePoints[knotI - k0] = x_.row(knotI);
            lagrangeForces[knotI - k0] = hydroMean_.row(knotI)/rho;
        }
        
        return;
    }

    //- Triangulate net
    triangulation(p,pgc);
    
    
    //- Save Lagrangian coordinates and forces
     
    double xc,yc,zc,x0,x1,x2,y0,y1,y2,z0,z1,z2,nx,ny,nz,mag,area; 
   
    lagrangePoints.resize(tend);
    lagrangeForces.resize(tend);
    
    int index = 0;
    int indexSide = 0;
    
    Vector3d side1, side2, normalVec;
    Vector3d v_rel, n_d, n_s, n_l;
 
    for (int i = 0; i < tend; i++)
    {
        // Coordinates
		x0 = tri_x[i][0];
		x1 = tri_x[i][1];
		x2 = tri_x[i][2];
		
		y0 = tri_y[i][0];
		y1 = tri_y[i][1];
		y2 = tri_y[i][2];
		
		z0 = tri_z[i][0];
		z1 = tri_z[i][1];
		z2 = tri_z[i][2];  
        
        xc = (x0 + x1 + x2)/3.0;
        yc = (y0 + y1 + y2)/3.0;
        zc = (z0 + z1 + z2)/3.0;
        
        lagrangePoints[i] << xc, yc, zc;
        
        // Forces
        side1 << x1-x0, y1-y0, z1-z0;
        side2 << x2-x0, y2-y0, z2-z0;
        
        normalVec = side1.cross(side2);
        mag = normalVec.norm();

        area = 0.5*mag;
        
        // a triangle folded to no area takes no force (and would divide by zero)
        normalVec /= (mag > 1.0e-12 ? mag : 1.0);

        const Eigen::Vector3d& coordI = lagrangePoints[i];
        
        if 
        (
            coordI(0) >= xstart[p->mpirank] && coordI(0) < xend[p->mpirank] &&
            coordI(1) >= ystart[p->mpirank] && coordI(1) < yend[p->mpirank] &&
            coordI(2) >= zstart[p->mpirank] && coordI(2) < zend[p->mpirank]
        )
        {
            //- Calculate relative velocity at knot
            
            v_rel << 
                p->ccipol1_a(a->u,coordI(0),coordI(1),coordI(2)) - tri_vel[i][0],
                p->ccipol2_a(a->v,coordI(0),coordI(1),coordI(2)) - tri_vel[i][1],
                p->ccipol3_a(a->w,coordI(0),coordI(1),coordI(2)) - tri_vel[i][2];
            
            
            // Calculate normal velocity vector
            
            double v_mag = v_rel.norm();
            
            n_d = v_rel/(v_mag + 1e-10);
           

            // Correct direciton of normal vector of triangle
    
            n_s = SIGN(n_d.dot(normalVec))*normalVec;
            
            
            // Angle between velocity and normal vector
            
            // the dot product of two unit vectors can come out just above 1 in floating point: acos would give NaN
            double thetan = acos(std::max(-1.0, std::min(1.0, double(n_d.dot(n_s)))));


            // Normal vector of lift force
            
            n_l = (n_d.cross(n_s)).cross(n_d).normalized();
            
            
            //- Get drag and lift force coefficients
            
            double cd, cl;

            double v_mag_corr = v_mag;
            
            double error = 1.0;
            int nIt = 0;

            while (error > 1e-3 && nIt < 10)
            {
                error = v_mag_corr;    
                
                screenForceCoeff(p,cd,cl,v_mag_corr,thetan,p->X321_Sn[nNet]);
                
                // Froude momentum theory: v cd/(2 (sqrt(1 + cd) - 1)), written as v (sqrt(1 + cd) + 1)/2, the same
                // without the division by zero of a triangle along the flow (cd -> 0), which gave an infinite force
                v_mag_corr = v_mag*0.5*(sqrt(1.0 + std::max(cd, -1.0)) + 1.0); 

                error = fabs(v_mag_corr - error);
                
                nIt++;
            }
            
            if (std::isnan(v_mag_corr))
            {
                v_mag_corr = v_mag;
                screenForceCoeff(p,cd,cl,v_mag_corr,thetan,p->X321_Sn[nNet]);
            }            
            

            // Save directional forces at lagrangian points (w/o density since multiplied later)

            lagrangeForces[i] = (mag > 1.0e-12) ? Vector3d(0.5*area*pow(v_mag_corr,2.0)*(cd*n_d + cl*n_l)) : Vector3d(Vector3d::Zero());
            
            //cout<<lagrangeForces[i]<<endl;

            //lagrangeForces[i] << tri_forces[i][0], tri_forces[i][1], tri_forces[i][2];
        }
        
        else
        {
            lagrangeForces[i] << 0.0, 0.0, 0.0;   
        }
    }    
    
    // the force of a point is on the rank that holds it, zero on the others: one reduction for all
    // points (it was three for each point: some 13 000 per stage for the 25 nets of OF1)
    std::vector<double> fsum(3*tend);
    for (int pI = 0; pI < tend; pI++)
    for (int q = 0; q < 3; q++)
    fsum[3*pI+q] = lagrangeForces[pI](q);
    
    pgc->globalsum(fsum.data(),3*tend);
    
    for (int pI = 0; pI < tend; pI++)
    lagrangeForces[pI] << fsum[3*pI], fsum[3*pI+1], fsum[3*pI+2];

}

