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

#include"force.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"amr_grid_lookup.h"
#include <math.h>


void force::force_calc(lexer* p, fdm *a, ghostcell *pgc)
{
    // this rank's pieces of the surface; with the mesh refinement those of its patches
    double F[7] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    
    // P 93 1 with the mesh refinement: the surface is stitched from the surfaces of level 0 and the
    // patches, cut by the centres of the pieces, so at a patch edge through a solid it has a gap or an
    // overlap of up to a piece.  The full pressure times that gap is a force error that grows with the
    // depth.  The pressure relative to p_h on the stitched surface (the gap then weighs with the
    // dynamic pressure only) plus p_h over the closed surface of level 0
    hyd = (amr!=nullptr && hyd_on(p)) ? 1 : 0;

    force_sum(p,a,F);
    
    if(amr!=nullptr)
    amr->solid_forces(ID,F);

    if(hyd==1)
    {
        double G[7] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0};
        hyd = 2;
        force_sum(p,a,G);
        hyd = 1;
        F[0] += G[0];
        F[1] += G[1];
        F[2] += G[2];
    }
    
    Fx = pgc->globalsum(F[0]);
    Fy = pgc->globalsum(F[1]);
    Fz = pgc->globalsum(F[2]);
    
    A_tot = pgc->globalsum(F[3]);
}

// the pieces of this grid: F = Fx, Fy, Fz, area, Ax, Ay, Px (added)
void force::force_sum(lexer* p, fdm *a, double *F)
{
    double density,viscosity;
    double du,dv,dw,dn,un;
    double xloc,yloc,zloc;
	double xlocvel,ylocvel,zlocvel;
    double sgnx,sgny,sgnz;
    double xp1,xp2,yp1,yp2,zp1,zp2;
    
    for(n=0;n<polygon_num;++n)
    {       
            // triangle
            if(numpt[n]==3)
            {
            // tri1
            x1 = ccpt[facet[n][0]][0];
            y1 = ccpt[facet[n][0]][1];
            z1 = ccpt[facet[n][0]][2];
            
            x2 = ccpt[facet[n][1]][0];
            y2 = ccpt[facet[n][1]][1];
            z2 = ccpt[facet[n][1]][2];
            
            x3 = ccpt[facet[n][2]][0];
            y3 = ccpt[facet[n][2]][1];
            z3 = ccpt[facet[n][2]][2];
            
            xc = (1.0/3.0)*(x1 + x2 + x3);
            yc = (1.0/3.0)*(y1 + y2 + y3);
            zc = (1.0/3.0)*(z1 + z2 + z3);
            
            at = sqrt(pow(x2-x1,2.0) + pow(y2-y1,2.0) + pow(z2-z1,2.0));
            bt = sqrt(pow(x2-x3,2.0) + pow(y2-y3,2.0) + pow(z2-z3,2.0));
            ct = sqrt(pow(x3-x1,2.0) + pow(y3-y1,2.0) + pow(z3-z1,2.0));
            
            st = 0.5*(at+bt+ct);
            
            A = sqrt(MAX(0.0,st*(st-at)*(st-bt)*(st-ct)));
            }
            
            //quadrilidral
            if(numpt[n]==4)
            {
            x1 = ccpt[facet[n][0]][0];
            y1 = ccpt[facet[n][0]][1];
            z1 = ccpt[facet[n][0]][2];
            
            x2 = ccpt[facet[n][1]][0];
            y2 = ccpt[facet[n][1]][1];
            z2 = ccpt[facet[n][1]][2];
            
            x3 = ccpt[facet[n][3]][0];
            y3 = ccpt[facet[n][3]][1];
            z3 = ccpt[facet[n][3]][2];
            
            x4 = ccpt[facet[n][2]][0];
            y4 = ccpt[facet[n][2]][1];
            z4 = ccpt[facet[n][2]][2];
            
            xc = (1.0/4.0)*(x1 + x2 + x3 + x4);
            yc = (1.0/4.0)*(y1 + y2 + y3 + y4);
            zc = (1.0/4.0)*(z1 + z2 + z3 + z4);
            
            
            //tri1
            at = sqrt(pow(x2-x1,2.0) + pow(y2-y1,2.0) + pow(z2-z1,2.0));
            bt = sqrt(pow(x2-x3,2.0) + pow(y2-y3,2.0) + pow(z2-z3,2.0));
            ct = sqrt(pow(x3-x1,2.0) + pow(y3-y1,2.0) + pow(z3-z1,2.0));
            
            st = 0.5*(at+bt+ct);

            A = sqrt(MAX(0.0,st*(st-at)*(st-bt)*(st-ct)));
            
            //tri2
            at = sqrt(pow(x3-x1,2.0) + pow(y3-y1,2.0) + pow(z3-z1,2.0));
            bt = sqrt(pow(x4-x3,2.0) + pow(y4-y3,2.0) + pow(z4-z3,2.0));
            ct = sqrt(pow(x4-x1,2.0) + pow(y4-y1,2.0) + pow(z4-z1,2.0));
            
            st = 0.5*(at+bt+ct);

            A += sqrt(MAX(0.0,st*(st-at)*(st-bt)*(st-ct)));
            }
            
            // the mesh refinement: the piece belongs to the finest grid at its centre
            if(amr!=nullptr && hyd!=2 && !amr_own(xc,yc,zc))
            continue;
            
            xp1 = x2-x1;
            yp1 = y2-y1;
            zp1 = z2-z1;
            
            xp2 = x3-x1;
            yp2 = y3-y1;
            zp2 = z3-z1;
        
            
            nx = yp1*zp2 - zp1*yp2;
            ny = zp1*xp2 - xp1*zp2;
            nz = xp1*yp2 - yp1*xp2;
            
            // a piece of four points: the normal of both of its triangles (1,2,3) and (1,3,4).  Where the
            // surface runs through grid nodes (the level set of a node 0: a box on the grid lines) points of
            // a piece coincide, the first triangle alone has no area and no normal, and the piece, with the
            // area of its second triangle, took no pressure: a symmetric box got a net force
            if(numpt[n]==4)
            {
                const double xp3 = x4-x1, yp3 = y4-y1, zp3 = z4-z1;
                nx += yp2*zp3 - zp2*yp3;
                ny += zp2*xp3 - xp2*zp3;
                nz += xp2*yp3 - yp2*xp3;
            }
            
            nx = fabs(nx);
            ny = fabs(ny);
            nz = fabs(nz);
            
            norm = sqrt(nx*nx + ny*ny + nz*nz);
            
            nx/=norm>1.0e-20?norm:1.0e20;
            ny/=norm>1.0e-20?norm:1.0e20;
            nz/=norm>1.0e-20?norm:1.0e20;
            //----

            
            i = p->posc_i(xc);
            j = p->posc_j(yc);
            k = p->posc_k(zc);
            
            sgnx = (a->solid(i+1,j,k)-a->solid(i-1,j,k))/(p->DXP[IM1] + p->DXP[IP]);
            sgny = (a->solid(i,j+1,k)-a->solid(i,j-1,k))/(p->DYP[JM1] + p->DYP[JP]);
            sgnz = (a->solid(i,j,k+1)-a->solid(i,j,k-1))/(p->DZP[KM1] + p->DZP[KP]);
            
            nx = nx*sgnx/fabs(fabs(sgnx)>1.0e-20?sgnx:1.0e20);
            ny = ny*sgny/fabs(fabs(sgny)>1.0e-20?sgny:1.0e20);
            nz = nz*sgnz/fabs(fabs(sgnz)>1.0e-20?sgnz:1.0e20);
            
            
            xloc = xc + nx*p->DXP[IP]*p->P91;
            yloc = yc + ny*p->DYP[JP]*p->P91;
            zloc = zc + nz*p->DZP[KP]*p->P91;
            
            xlocvel = xc + nx*p->DXP[IP];
            ylocvel = yc + ny*p->DYP[JP];
            zlocvel = zc + nz*p->DZP[KP];
            
            uval = p->ccipol1_a(a->u,xlocvel,ylocvel,zlocvel);
            vval = p->ccipol2_a(a->v,xlocvel,ylocvel,zlocvel);
            wval = p->ccipol3_a(a->w,xlocvel,ylocvel,zlocvel);
            
            // wall shear tau = mu * u_t/dn: tangential velocity at the sample
            // point (u = 0 on the fixed wall) over its distance from the wall
            dn = sqrt(pow(nx*p->DXP[IP],2.0) + pow(ny*p->DYP[JP],2.0) + pow(nz*p->DZP[KP],2.0));
            dn = dn>1.0e-20?dn:1.0e20;
            un = uval*nx + vval*ny + wval*nz;
            
            du = (uval - un*nx)/dn;
            dv = (vval - un*ny)/dn;
            dw = (wval - un*nz)/dn;
            
            pval =      p->ccipol4a(a->press,xloc,yloc,zloc) - p->pressgage;

            if(hyd>0)
            {
                // hyd 1: at the sample point of the pressure; hyd 2: on the surface itself
                const double zh = (hyd==1) ? zloc : zc;
                const double ph = zh<p->phimean ? p->W1*fabs(p->W22)*(p->phimean-zh) : 0.0;
                if(hyd==1)
                pval -= ph;
                if(hyd==2)
                {
                    pval = ph;
                    du = dv = dw = 0.0;
                }
            }
            density =   p->ccipol4a(a->ro,xloc,yloc,zloc);
            viscosity = p->ccipol4a(a->visc,xloc,yloc,zloc);
            phival =    p->ccipol4a(a->phi,xloc,yloc,zloc);
            
            if(p->P82==1)
            viscosity += p->ccipol4a(a->eddyv,xloc,yloc,zloc);   
            
            i = p->posc_i(xloc);
            j = p->posc_j(yloc);
            k = p->posc_k(zloc);
            
            // Force
            if((phival>-1.6*p->DXM || p->P92==1) && a->topo(i,j,k)>0.0)
            {
            F[0] += -(pval)*A*nx
                       + density*viscosity*A*du;
                       
            F[1] += -(pval)*A*ny
                       + density*viscosity*A*dv;
                    
            F[2] += -(pval)*A*nz
                       + density*viscosity*A*dw;   
                       
            }
    F[4]+=A*nx;
    F[5]+=A*ny;
    
    F[6] += pval*nx/fabs(nx);
    
    F[3]+=A;
    }
}




