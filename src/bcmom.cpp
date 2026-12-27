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

#include "bcmom.h"
#include "lexer.h"
#include "bc_noflux.h"
#include "cfd_ghost_device.h"
#include "fdm.h"
#include "ghostcell.h"
#include "turbulence.h"

bcmom::bcmom(lexer *p) : surftens(p), roughness(p), kappa(0.4)
{
}

void bcmom::bcmom_start(fdm *a, lexer *p, ghostcell *pgc, turbulence *pturb, field &b, int gcval)
{
    wall_laws(p,a,pturb,b,gcval);
    surface_tension(a,p,a->phi,gcval);
}

void bcmom::wall_laws(lexer *p, fdm *a, turbulence *pturb, field &b, int gcval)
{
    if(p->B10!=0)
    {
        int q;

        if(gcval==10)
        {
            QGC1LOOP
            if((p->gcb1[q][4]==5 || p->gcb1[q][4]==21 || p->gcb1[q][4]==22 || p->gcb1[q][4]==41 || p->gcb1[q][4]==42 || p->gcb1[q][4]==43) && p->gcb1[q][3]!=1 && p->gcb1[q][3]!=4 && !bc_periodic_face(p,p->gcb1[q][0],p->gcb1[q][1],p->gcb1[q][2],p->gcb1[q][3]))
            wall_law_u(p,a,pturb,b,p->gcb1[q][0], p->gcb1[q][1], p->gcb1[q][2], p->gcb1[q][3], p->gcb1[q][4]);

            QGCDF1LOOP
            if(p->gcdf1[q][3]!=1 && p->gcdf1[q][3]!=4)   // tangential faces only, as in the gcb1 loop above
            wall_law_u(p,a,pturb,b,p->gcdf1[q][0], p->gcdf1[q][1], p->gcdf1[q][2], p->gcdf1[q][3], p->gcdf1[q][4],
                       body_vel(p,a,b,0,p->gcdf1[q][0], p->gcdf1[q][1], p->gcdf1[q][2], p->gcdf1[q][3]));
        }
        else if(gcval==11 && p->j_dir==1)
        {
            QGC2LOOP
            if((p->gcb2[q][4]==5 || p->gcb2[q][4]==21 || p->gcb2[q][4]==22 || p->gcb2[q][4]==41 || p->gcb2[q][4]==42 || p->gcb2[q][4]==43) && p->gcb2[q][3]!=2 && p->gcb2[q][3]!=3 && !bc_periodic_face(p,p->gcb2[q][0],p->gcb2[q][1],p->gcb2[q][2],p->gcb2[q][3]))
            wall_law_v(p,a,pturb,b,p->gcb2[q][0], p->gcb2[q][1], p->gcb2[q][2], p->gcb2[q][3], p->gcb2[q][4]);

            QGCDF2LOOP
            if(p->gcdf2[q][3]!=2 && p->gcdf2[q][3]!=3)   // tangential faces only, as in the gcb2 loop above
            wall_law_v(p,a,pturb,b,p->gcdf2[q][0], p->gcdf2[q][1], p->gcdf2[q][2], p->gcdf2[q][3], p->gcdf2[q][4],
                       body_vel(p,a,b,1,p->gcdf2[q][0], p->gcdf2[q][1], p->gcdf2[q][2], p->gcdf2[q][3]));
        }
        else if(gcval==12)
        {
            QGC3LOOP
            if((p->gcb3[q][4]==5 || p->gcb3[q][4]==21 || p->gcb3[q][4]==22 || p->gcb3[q][4]==41 || p->gcb3[q][4]==42 || p->gcb3[q][4]==43) && p->gcb3[q][3]!=5 && p->gcb3[q][3]!=6 && !bc_periodic_face(p,p->gcb3[q][0],p->gcb3[q][1],p->gcb3[q][2],p->gcb3[q][3]))
            wall_law_w(p,a,pturb,b,p->gcb3[q][0], p->gcb3[q][1], p->gcb3[q][2], p->gcb3[q][3], p->gcb3[q][4]);

            QGCDF3LOOP
            if(p->gcdf3[q][3]!=5 && p->gcdf3[q][3]!=6)   // tangential faces only, as in the gcb3 loop above
            wall_law_w(p,a,pturb,b,p->gcdf3[q][0], p->gcdf3[q][1], p->gcdf3[q][2], p->gcdf3[q][3], p->gcdf3[q][4],
                       body_vel(p,a,b,2,p->gcdf3[q][0], p->gcdf3[q][1], p->gcdf3[q][2], p->gcdf3[q][3]));
        }
    }
}

// velocity of a 6DOF body (X 10) at the direct-forcing face cs of the velocity point (ii,jj,kk) of component c:
// the velocity of the point on the other side of the face if it lies inside a body (fb < 0 there; the direct
// forcing holds it at the body velocity); 0 at the faces of solids and topography. The wall law then acts on the
// velocity relative to the moving surface (it used the absolute velocity: a moving body braked the fluid next to
// it towards rest instead of dragging it along)
double bcmom::body_vel(lexer *p, fdm *a, field &b, int c, int ii, int jj, int kk, int cs)
{
    if(p->X10==0)
    return 0.0;

    if(cs==1) --ii;
    else if(cs==4) ++ii;
    else if(cs==3) --jj;
    else if(cs==2) ++jj;
    else if(cs==5) --kk;
    else if(cs==6) ++kk;

    // level set of the bodies at the velocity point: the mean of its two cells
    const double phib = 0.5*(a->fb(ii,jj,kk) + a->fb(ii+(c==0),jj+(c==1),kk+(c==2)));

    if(phib<0.0)
        return b(ii,jj,kk);
    else
        return 0.0;
}

void bcmom::wall_law_u(lexer *p, fdm *a, turbulence *pturb, field &b, int ii, int jj, int kk, int cs, int bc, double ub)
{
    double uplus,ks,z0;
    double deltaZ = 0.0;

    i = ii;
    j = jj;
    k = kk;

    if(cs==2 || cs==3)
        deltaZ = p->DYN[JP];
    else if(cs==5 || cs==6)
        deltaZ = p->DZN[KP];

    z0 = 0.5*deltaZ;

    ks = ks_val(p,a,ii,jj,kk,cs,bc);

    if(30.0*z0<ks)
    z0 = ks/30.0;

    uplus = uplus_wall(z0,ks);

    // b: velocity of the RK stage, relative to the wall (ub: a moving 6DOF body, 0 otherwise)
    const double ur = b(i,j,k) - ub;
    a->F(i,j,k) -= ((fabs(ur)*ur)/(uplus*uplus*deltaZ));
}

void bcmom::wall_law_v(lexer *p, fdm *a, turbulence *pturb, field &b, int ii, int jj, int kk, int cs, int bc, double ub)
{
    double uplus,ks,z0;
    double deltaZ = 0.0;

    i = ii;
    j = jj;
    k = kk;

    if(cs==1 || cs==4)
        deltaZ = p->DXN[IP];
    else if(cs==5 || cs==6)
        deltaZ = p->DZN[KP];

    z0 = 0.5*deltaZ;

    ks = ks_val(p,a,ii,jj,kk,cs,bc);

    if(30.0*z0<ks)
    z0 = ks/30.0;

    uplus = uplus_wall(z0,ks);

    // b: velocity of the RK stage, relative to the wall (ub: a moving 6DOF body, 0 otherwise)
    const double ur = b(i,j,k) - ub;
    a->G(i,j,k) -= ((fabs(ur)*ur)/(uplus*uplus*deltaZ));
}

void bcmom::wall_law_w(lexer *p, fdm *a, turbulence *pturb, field &b, int ii, int jj, int kk, int cs, int bc, double ub)
{
    double uplus,ks,z0;
    double deltaZ = 0.0;

    i = ii;
    j = jj;
    k = kk;

    if(cs==1 || cs==4)
        deltaZ = p->DXN[IP];
    else if(cs==2 || cs==3)
        deltaZ = p->DYN[JP];

    z0 = 0.5*deltaZ;

    ks = ks_val(p,a,ii,jj,kk,cs,bc);

    if(30.0*z0<ks)
    z0 = ks/30.0;

    uplus = uplus_wall(z0,ks);

    // b: velocity of the RK stage, relative to the wall (ub: a moving 6DOF body, 0 otherwise)
    const double ur = b(i,j,k) - ub;
    a->H(i,j,k) -= ((fabs(ur)*ur)/(uplus*uplus*deltaZ));
}

bool bcmom::wall_list(lexer *p, fdm *a, int c, cfd_wall_list &L)
{
    // the roughness of a sediment bed and the velocity of a body change from step to step
    if(p->W5>1.0e-10 || p->S10>0 || p->X10>0 || (c==1 && p->j_dir!=1))
    return false;

    const long ncell = long(p->imax)*p->jmax*p->kmax;

    if(p->B10!=0)
    {
        int **gcb = (c==0) ? p->gcb1 : ((c==1) ? p->gcb2 : p->gcb3);
        int **gcdf = (c==0) ? p->gcdf1 : ((c==1) ? p->gcdf2 : p->gcdf3);
        const int nb = (c==0) ? p->gcb1_count : ((c==1) ? p->gcb2_count : p->gcb3_count);
        const int nd = (c==0) ? p->gcdf1_count : ((c==1) ? p->gcdf2_count : p->gcdf3_count);
        // the sides across the component
        const int n1 = (c==0) ? 1 : ((c==1) ? 2 : 5), n2 = (c==0) ? 4 : ((c==1) ? 3 : 6);

        for(int m=0; m<nb+nd; ++m)
        {
            const int *g = (m<nb) ? gcb[m] : gcdf[m-nb];
            const int cs = g[3], bc = g[4];

            if(cs<=0 || cs==n1 || cs==n2)
            continue;

            if(m<nb && (!(bc==5 || bc==21 || bc==22 || bc==41 || bc==42 || bc==43) || bc_periodic_face(p,g[0],g[1],g[2],cs)))
            continue;

            // wall_law_u, wall_law_v, wall_law_w
            const double dz = (cs==1 || cs==4) ? p->DXN[g[0]+marge] : ((cs==2 || cs==3) ? p->DYN[g[1]+marge] : p->DZN[g[2]+marge]);
            double z0 = 0.5*dz;
            const double ks = ks_val(p,a,g[0],g[1],g[2],cs,bc);

            if(30.0*z0<ks)
            z0 = ks/30.0;

            const double uplus = uplus_wall(z0,ks);

            if(!L.add((long(g[0])-p->imin)*p->jmax*p->kmax + (long(g[1])-p->jmin)*p->kmax + g[2]-p->kmin,uplus*uplus*dz))
            return false;
        }
    }

    return L.finish(ncell);
}
