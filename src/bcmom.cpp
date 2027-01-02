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
#include "wall_speed.h"
#include "wall_cut.h"

bcmom::bcmom(lexer *p) : surftens(p), roughness(p), kappa(0.4)
{
}

void bcmom::bcmom_start(fdm *a, lexer *p, ghostcell *pgc, turbulence *pturb, field &b, field &U, field &V, field &W, int gcval)
{
    wall_laws(p,a,pturb,b,U,V,W,gcval);
    surface_tension(a,p,a->phi,gcval);
}

void bcmom::wall_laws(lexer *p, fdm *a, turbulence *pturb, field &b, field &U, field &V, field &W, int gcval)
{
    if(p->B10!=0)
    {
        int q;
        field *const vel[3] = {&U,&V,&W};

        // D 1 2: the solids and the bed with the area and the normal of the wall in the cut cells (wall_cut.h); the lists
        // of the direct forcing faces for the bodies
        const bool cut = wall_cut_active(p,a);
        if(cut && (gcval!=11 || p->j_dir==1))
        wall_law_cut(p,a,b,vel,gcval-10);

        if(gcval==10)
        {
            QGC1LOOP
            if((p->gcb1[q][4]==5 || p->gcb1[q][4]==21 || p->gcb1[q][4]==22 || p->gcb1[q][4]==41 || p->gcb1[q][4]==42 || p->gcb1[q][4]==43) && p->gcb1[q][3]!=1 && p->gcb1[q][3]!=4 && !bc_periodic_face(p,p->gcb1[q][0],p->gcb1[q][1],p->gcb1[q][2],p->gcb1[q][3]))
            wall_law_u(p,a,b,vel,p->gcb1[q][0], p->gcb1[q][1], p->gcb1[q][2], p->gcb1[q][3], p->gcb1[q][4],false);

            QGCDF1LOOP
            if(p->gcdf1[q][3]!=1 && p->gcdf1[q][3]!=4 && (!cut || !cut_face(p,a,0,p->gcdf1[q])))   // tangential faces only, as in the gcb1 loop above
            wall_law_u(p,a,b,vel,p->gcdf1[q][0], p->gcdf1[q][1], p->gcdf1[q][2], p->gcdf1[q][3], p->gcdf1[q][4],true);
        }
        else if(gcval==11 && p->j_dir==1)
        {
            QGC2LOOP
            if((p->gcb2[q][4]==5 || p->gcb2[q][4]==21 || p->gcb2[q][4]==22 || p->gcb2[q][4]==41 || p->gcb2[q][4]==42 || p->gcb2[q][4]==43) && p->gcb2[q][3]!=2 && p->gcb2[q][3]!=3 && !bc_periodic_face(p,p->gcb2[q][0],p->gcb2[q][1],p->gcb2[q][2],p->gcb2[q][3]))
            wall_law_v(p,a,b,vel,p->gcb2[q][0], p->gcb2[q][1], p->gcb2[q][2], p->gcb2[q][3], p->gcb2[q][4],false);

            QGCDF2LOOP
            if(p->gcdf2[q][3]!=2 && p->gcdf2[q][3]!=3 && (!cut || !cut_face(p,a,1,p->gcdf2[q])))   // tangential faces only, as in the gcb2 loop above
            wall_law_v(p,a,b,vel,p->gcdf2[q][0], p->gcdf2[q][1], p->gcdf2[q][2], p->gcdf2[q][3], p->gcdf2[q][4],true);
        }
        else if(gcval==12)
        {
            QGC3LOOP
            if((p->gcb3[q][4]==5 || p->gcb3[q][4]==21 || p->gcb3[q][4]==22 || p->gcb3[q][4]==41 || p->gcb3[q][4]==42 || p->gcb3[q][4]==43) && p->gcb3[q][3]!=5 && p->gcb3[q][3]!=6 && !bc_periodic_face(p,p->gcb3[q][0],p->gcb3[q][1],p->gcb3[q][2],p->gcb3[q][3]))
            wall_law_w(p,a,b,vel,p->gcb3[q][0], p->gcb3[q][1], p->gcb3[q][2], p->gcb3[q][3], p->gcb3[q][4],false);

            QGCDF3LOOP
            if(p->gcdf3[q][3]!=5 && p->gcdf3[q][3]!=6 && (!cut || !cut_face(p,a,2,p->gcdf3[q])))   // tangential faces only, as in the gcb3 loop above
            wall_law_w(p,a,b,vel,p->gcdf3[q][0], p->gcdf3[q][1], p->gcdf3[q][2], p->gcdf3[q][3], p->gcdf3[q][4],true);
        }
    }
}

void bcmom::wall_law_cut(lexer *p, fdm *a, field &b, field *const *vel, int c)
{
    if(!cw_done[c] || cw_sum[c]!=a->ap_sum || cw_a[c]!=a)
    {
        wall_cut_list(p,a,c,cw[c]);
        cw_done[c] = true;
        cw_sum[c] = a->ap_sum;
        cw_a[c] = a;
    }

    field *const FF[3] = {&a->F,&a->G,&a->H};
    field &F = *FF[c];

    for(const cut_wall &w : cw[c])
    {
        i = w.i;
        j = w.j;
        k = w.k;

        const double ks = ks_val(p,a,i,j,k,w.cs,48);
        double z0 = w.z;

        if(30.0*z0<ks)
        z0 = ks/30.0;

        const double uplus = uplus_wall(z0,ks);

        const double tau = wall_cut_square(p,a,w,c,b,vel)/(uplus*uplus);

        if(w.w0>0.0)
        F(i,j,k) -= tau*w.w0;

        if(w.w1>0.0)
        F(i+w.di,j+w.dj,k+w.dk) -= tau*w.w1;
    }
}

// D 1 2: the closed face on the other side of a direct forcing face is one of a solid or the bed, not of a body
bool bcmom::cut_face(lexer *p, fdm *a, int c, const int *g)
{
    const int ii = g[0] + (g[3]==4) - (g[3]==1);
    const int jj = g[1] + (g[3]==2) - (g[3]==3);
    const int kk = g[2] + (g[3]==6) - (g[3]==5);

    return (c==0 ? a->apx(ii,jj,kk) : (c==1 ? a->apy(ii,jj,kk) : a->apz(ii,jj,kk)))==0.0;
}

// |U| u at the face cs of the velocity point (ii,jj,kk) of component c, with the speed along the wall (wall_speed.h)
// and the velocities of the RK stage. At a direct-forcing face of a 6DOF body (X 10) relative to the body: the
// velocities of the points on the other side of the face if they lie inside a body (fb < 0 there; the direct
// forcing holds them at the body velocity); solids and topography are at rest. With the absolute velocity a moving
// body braked the fluid next to it towards rest instead of dragging it along
double bcmom::wall_vel(lexer *p, fdm *a, field &b, field *const *vel, int c, int ii, int jj, int kk, int cs, bool df)
{
    const int d = wall_other(c,cs);
    const bool two = (d!=1 || p->j_dir==1);

    double ur = b(ii,jj,kk);
    double ut = two ? wall_mean(*vel[d],c,d,ii,jj,kk) : 0.0;

    if(df && p->X10>0)
    {
    ii += (cs==4) - (cs==1);
    jj += (cs==2) - (cs==3);
    kk += (cs==6) - (cs==5);

        // level set of the bodies at the velocity point: the mean of its two cells
        if(0.5*(a->fb(ii,jj,kk) + a->fb(ii+(c==0),jj+(c==1),kk+(c==2)))<0.0)
        {
        ur -= b(ii,jj,kk);

        if(two)
        ut -= wall_mean(*vel[d],c,d,ii,jj,kk);
        }
    }

    return wall_square(ur,ut);
}

void bcmom::wall_law_u(lexer *p, fdm *a, field &b, field *const *vel, int ii, int jj, int kk, int cs, int bc, bool df)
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

    a->F(i,j,k) -= wall_vel(p,a,b,vel,0,ii,jj,kk,cs,df)/(uplus*uplus*deltaZ);
}

void bcmom::wall_law_v(lexer *p, fdm *a, field &b, field *const *vel, int ii, int jj, int kk, int cs, int bc, bool df)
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

    a->G(i,j,k) -= wall_vel(p,a,b,vel,1,ii,jj,kk,cs,df)/(uplus*uplus*deltaZ);
}

void bcmom::wall_law_w(lexer *p, fdm *a, field &b, field *const *vel, int ii, int jj, int kk, int cs, int bc, bool df)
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

    a->H(i,j,k) -= wall_vel(p,a,b,vel,2,ii,jj,kk,cs,df)/(uplus*uplus*deltaZ);
}

bool bcmom::wall_list(lexer *p, fdm *a, int c, cfd_wall_list &L)
{
    // the roughness of a sediment bed changes from step to step (the faces of a body: wall_list_body)
    // (D 1 2: the oblique walls of the cut cells are not in the list of the device)
    if(p->W5>1.0e-10 || p->S10>0 || (c==1 && p->j_dir!=1) || (p->B10!=0 && wall_cut_active(p,a)))
    return false;

    const long ncell = long(p->imax)*p->jmax*p->kmax;

    if(p->B10!=0)
    {
        int **gcb = (c==0) ? p->gcb1 : ((c==1) ? p->gcb2 : p->gcb3);
        int **gcdf = (c==0) ? p->gcdf1 : ((c==1) ? p->gcdf2 : p->gcdf3);
        const int nb = (c==0) ? p->gcb1_count : ((c==1) ? p->gcb2_count : p->gcb3_count);
        const int nd = (p->X10>0) ? 0 : ((c==0) ? p->gcdf1_count : ((c==1) ? p->gcdf2_count : p->gcdf3_count));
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

            if(!L.add((long(g[0])-p->imin)*p->jmax*p->kmax + (long(g[1])-p->jmin)*p->kmax + g[2]-p->kmin,uplus*uplus*dz,
                      (p->j_dir==1 || wall_other(c,cs)!=1) ? wall_other(c,cs) : -1))
            return false;
        }
    }

    return L.finish(ncell);
}

bool bcmom::wall_list_body(lexer *p, fdm *a, int c, cfd_wall_list &L)
{
    if(p->B10!=0 && p->X10>0)
    {
        int **gcdf = (c==0) ? p->gcdf1 : ((c==1) ? p->gcdf2 : p->gcdf3);
        const int nd = (c==0) ? p->gcdf1_count : ((c==1) ? p->gcdf2_count : p->gcdf3_count);
        const int n1 = (c==0) ? 1 : ((c==1) ? 2 : 5), n2 = (c==0) ? 4 : ((c==1) ? 3 : 6);

        for(int m=0; m<nd; ++m)
        {
            const int *g = gcdf[m];
            const int cs = g[3];

            if(cs<=0 || cs==n1 || cs==n2)
            continue;

            const double dz = (cs==1 || cs==4) ? p->DXN[g[0]+marge] : ((cs==2 || cs==3) ? p->DYN[g[1]+marge] : p->DZN[g[2]+marge]);
            double z0 = 0.5*dz;
            const double ks = ks_val(p,a,g[0],g[1],g[2],cs,g[4]);

            if(30.0*z0<ks)
            z0 = ks/30.0;

            const double uplus = uplus_wall(z0,ks);

            // wall_vel: the point behind the face lies in the body
            const int ii = g[0] + (cs==4) - (cs==1), jj = g[1] + (cs==2) - (cs==3), kk = g[2] + (cs==6) - (cs==5);
            const bool in = 0.5*(a->fb(ii,jj,kk) + a->fb(ii+(c==0),jj+(c==1),kk+(c==2)))<0.0;

            if(!L.add((long(g[0])-p->imin)*p->jmax*p->kmax + (long(g[1])-p->jmin)*p->kmax + g[2]-p->kmin,uplus*uplus*dz,
                      (p->j_dir==1 || wall_other(c,cs)!=1) ? wall_other(c,cs) : -1,in ? cs : 0))
            return false;
        }
    }

    return L.finish(long(p->imax)*p->jmax*p->kmax);
}
