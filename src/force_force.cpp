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

// The pressure at the sample point of a piece (P 91 cells off the surface): linear between the cell centres
// around it (ccipol4a) where all of them lie in the fluid.  With the direct forcing the pressure of the
// cells inside a solid is not that of the fluid: the projection runs through the solid, whose cells hold
// no gravity (a block on the bed in still water, 1 cm cells: 2712 Pa in the first cell inside against 2892 Pa
// outside, at the bed), and a sample point between a fluid and a solid cell took part of it: the force on one
// side of the block 2.3 % low.  On a body with both sides on one grid the two errors cancel; with the mesh
// refinement and a patch edge through the body they do not (0.082 N across a block with 3.35 N per side).
// Now from the cells of the stencil in the fluid only (the solid and the bed positive, no wall cell), their
// weights kept, and from their centre to the point with the weight of the fluid (rho g).  No fluid cell in
// the stencil: as before
double force::press_fluid(lexer *p, fdm *a, double xp, double yp, double zp, bool &fluid)
{
    fluid = true;
    const int is = i, js = j, ks = k;

    i = p->posf_i(xp);
    j = p->posf_j(yp);
    k = p->posf_k(zp);

    const double wa = (p->XP[IP1]-xp)/p->DXP[IP];
    const double wb = (p->j_dir==1) ? (p->YP[JP1]-yp)/p->DYP[JP] : 1.0;
    const double wc = (p->ZP[KP1]-zp)/p->DZP[KP];
    const int i0 = i, j0 = j, k0 = k;
    const int nb = (p->j_dir==1) ? 2 : 1;

    double sw = 0.0, sp = 0.0, sr = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
    int nfluid = 0;
    for(int qa=0; qa<2; ++qa)
    for(int qb=0; qb<nb; ++qb)
    for(int qc=0; qc<2; ++qc)
    {
        i = i0+qa;
        j = j0+qb;
        k = k0+qc;
        const double w = (qa==0 ? wa : 1.0-wa)*(qb==0 ? wb : 1.0-wb)*(qc==0 ? wc : 1.0-wc);
        if(!(a->solid(i,j,k)>0.0 && a->topo(i,j,k)>0.0 && p->flag4[IJK]>0))
        continue;
        ++nfluid;
        sw += w;
        sp += w*a->press(i,j,k);
        sr += w*a->ro(i,j,k);
        sx += w*p->XP[IP];
        sy += w*p->YP[JP];
        sz += w*p->ZP[KP];
    }

    i = is;
    j = js;
    k = ks;

    if(nfluid==2*nb*2)
    return p->ccipol4a(a->press,xp,yp,zp);

    if(sw<1.0e-6)
    {
        fluid = false;
        return p->ccipol4a(a->press,xp,yp,zp);
    }

    double val = sp/sw + sr/sw*(p->W20*(xp-sx/sw) + p->W22*(zp-sz/sw));
    if(p->j_dir==1)
    val += sr/sw*p->W21*(yp-sy/sw);
    return val;
}

// the pieces of this grid: F = Fx, Fy, Fz, area, Ax, Ay, Px (added)
void force::force_sum(lexer* p, fdm *a, double *F)
{
    double density,viscosity;
    double du,dv,dw,dn,un;
    double xloc,yloc,zloc;
	double xlocvel,ylocvel,zlocvel;
    double sgnx,sgny,sgnz,sgn;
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
            
            // out of the solid: the normal as a whole along the gradient of the level set.  First each
            // component took the sign of its own difference, and lost its value where that is 0: the pieces of
            // the top of a block next to its corner slope, the differences in x of the cells under them are 0,
            // and the side of the block was 1.2 mm of 153 mm short: the surface of the force did not close
            sgn = nx*sgnx + ny*sgny + nz*sgnz;
            
            // no gradient along the normal (a wall of one cell): the level set on both sides of the piece
            if(fabs(sgn)<1.0e-3)
            {
            const double hx = 0.5*nx*p->DXP[IP], hy = 0.5*ny*p->DYP[JP], hz = 0.5*nz*p->DZP[KP];
            sgn = p->ccipol4a(a->solid,xc+hx,yc+hy,zc+hz) - p->ccipol4a(a->solid,xc-hx,yc-hy,zc-hz);
            }
            
            if(sgn<0.0)
            {
            nx = -nx;
            ny = -ny;
            nz = -nz;
            }
            
            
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
            
            bool fluid;
            pval = press_fluid(p,a,xloc,yloc,zloc,fluid);
            
            // no fluid around the sample point (the pieces that cut an edge or a corner of a body lie up to half
            // a cell under its surface): further out along the normal, a quarter of a cell at a time, and
            // from there back with the weight of the fluid.  With D 32 2 the closed cells hold no pressure (0
            // Pa), and these pieces took none: a symmetric block in still water got a side force of 0.9 N
            for(int m=1; m<=6 && !fluid; ++m)
            {
                const double hx = 0.25*m*nx*p->DXP[IP], hy = 0.25*m*ny*p->DYP[JP], hz = 0.25*m*nz*p->DZP[KP];
                const double pm = press_fluid(p,a,xloc+hx,yloc+hy,zloc+hz,fluid);
                if(fluid)
                pval = pm - p->ccipol4a(a->ro,xloc+hx,yloc+hy,zloc+hz)*(p->W20*hx + p->W21*hy + p->W22*hz);
            }
            
            density =   p->ccipol4a(a->ro,xloc,yloc,zloc);
            
            // from the sample point (P 91 cells off the surface) to the piece itself with the weight of the fluid:
            // the pressure under a body was taken too deep, that above it too high up, a buoyancy too large by
            // 2 P91 dx over the height of the body (2 P91 dx over the diameter for a cylinder)
            pval -= density*(p->W20*(xloc-xc) + p->W21*(yloc-yc) + p->W22*(zloc-zc));
            pval -= p->pressgage;

            if(hyd>0)
            {
                // on the surface, as the pressure
                const double ph = zc<p->phimean ? p->W1*fabs(p->W22)*(p->phimean-zc) : 0.0;
                if(hyd==1)
                pval -= ph;
                if(hyd==2)
                {
                    pval = ph;
                    du = dv = dw = 0.0;
                }
            }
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




