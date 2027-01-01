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

#include"force.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"roughness.h"
#include"wall_speed.h"
#include"wall_cut.h"
#include"host_threads.h"
#include<vector>
#include<math.h>

// The friction on the solids with the wall law (B 10): the stress that the momentum equations take from the
// fluid at the direct forcing faces of the solid (bcmom::wall_law_u, _v, _w), rho |U| u / u+^2 on the area of
// the face, summed over the faces in the box.  The diffusion has no gradient through these faces
// (diff_walllaw), so this is all the friction there is.  The slope of the velocity at the surface times the
// molecular viscosity gave 1/250 of it in a channel with 20 cells over its height
void force::wall_law_sum(lexer *p, fdm *a, double *F)
{
    const double kappa = 0.4;
    field *const vf[3] = {&a->u,&a->v,&a->w};
    const bool cut = wall_cut_active(p,a);

    for(int c=0; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        int **g = (c==0) ? p->gcdf1 : ((c==1) ? p->gcdf2 : p->gcdf3);
        const int count = (c==0) ? p->gcdf1_count : ((c==1) ? p->gcdf2_count : p->gcdf3_count);
        // the faces across the component carry no wall law
        const int n1 = (c==0) ? 1 : ((c==1) ? 2 : 5), n2 = (c==0) ? 4 : ((c==1) ? 3 : 6);
        const int ci = (c==0), cj = (c==1), ck = (c==2);

        // D 1 2: the walls in the cut cells (bcmom::wall_law_cut)
        if(cut)
        {
            roughness rough(p);
            std::vector<cut_wall> L;
            wall_cut_list(p,a,c,L);

            for(const cut_wall &w : L)
            {
                if(w.w0<=0.0)
                continue;

                i = w.i;
                j = w.j;
                k = w.k;

                // in the box: the closed cell behind the wall, or the cut cell itself
                const int s = (w.plane && w.o>=1.0) ? 1 : 0;
                const int di = s*((w.cs==4) - (w.cs==1)), dj = s*((w.cs==2) - (w.cs==3)), dk = s*((w.cs==6) - (w.cs==5));
                const double x = p->XP[IP+di], y = p->YP[JP+dj], z = p->ZP[KP+dk];
                if(x<xs || x>=xe || z<zs || z>=ze || (p->j_dir==1 && (y<ys || y>=ye)))
                continue;

                // a solid, not the bed
                if(p->solidread==0 || (p->topoforcing>0 && a->topo(i+di,j+dj,k+dk)<=a->solid(i+di,j+dj,k+dk)))
                continue;

                if(amr!=nullptr && !amr_own(p->XP[IP],p->YP[JP],p->ZP[KP]))
                continue;

                const double ph = 0.5*(a->phi(i,j,k) + a->phi(i+ci,j+cj,k+ck));
                if(ph<=-1.6*p->DXM && p->P92!=1)
                continue;

                double z0 = w.z;
                const double kr = rough.ks_val(p,a,i,j,k,w.cs,48);
                if(30.0*z0<kr)
                z0 = kr/30.0;
                const double uplus = (1.0/kappa)*MAX(1.0,log(30.0*(z0/kr)));

                const double vol = (c==0 ? p->DXP[IP] : p->DXN[IP])*(c==1 ? p->DYP[JP] : p->DYN[JP])*(c==2 ? p->DZP[KP] : p->DZN[KP]);
                const double ro = 0.5*(a->ro(i,j,k) + a->ro(i+ci,j+cj,k+ck));

                F[c] += ro*wall_cut_square(p,a,w,c,*vf[c],vf)/(uplus*uplus)*w.w0*vol;
            }
        }

        // (N 60 on one rank: in threads, i, j, k local; the sum in the order of the faces)
        std::vector<double> tau(size_t(count),0.0);

        host_par_if(count,64L*count,[&](int m0, int m1)
        {
        roughness rough(p);

        for(int m=m0; m<m1; ++m)
        {
            const int cs = g[m][3];
            if(cs<=0 || cs==n1 || cs==n2)
            continue;

            const int i = g[m][0], j = g[m][1], k = g[m][2];

            const int di = (cs==4) - (cs==1), dj = (cs==2) - (cs==3), dk = (cs==6) - (cs==5);

            // in the box: the centre of the solid cell at the face.  A box right around the solid has all of
            // its faces, and boxes next to each other share none
            const double x = p->XP[IP+di], y = p->YP[JP+dj], z = p->ZP[KP+dk];
            if(x<xs || x>=xe || z<zs || z>=ze || (p->j_dir==1 && (y<ys || y>=ye)))
            continue;

            // D 1 2: done above
            if(cut)
            continue;

            // the solid on the other side of the face, not the bed or a body
            if(a->solid(i+di,j+dj,k+dk)>=0.0 && a->solid(i+di+ci,j+dj+cj,k+dk+ck)>=0.0)
            continue;
            if(a->topo(i,j,k)<=0.0)
            continue;

            // the mesh refinement: the leaf cells
            if(amr!=nullptr && !amr_own(p->XP[IP],p->YP[JP],p->ZP[KP]))
            continue;

            // the water only, as the pieces of the surface (P 92 1: and the air)
            const double ph = 0.5*(a->phi(i,j,k) + a->phi(i+ci,j+cj,k+ck));
            if(ph<=-1.6*p->DXM && p->P92!=1)
            continue;

            const double dn = (di!=0) ? p->DXN[IP] : ((dj!=0) ? p->DYN[JP] : p->DZN[KP]);
            const double area = (c==0 ? p->DXP[IP] : p->DXN[IP])*(c==1 ? p->DYP[JP] : p->DYN[JP])*(c==2 ? p->DZP[KP] : p->DZN[KP])/dn;

            // bcmom::wall_law_u
            double z0 = 0.5*dn;
            const double kr = rough.ks_val(p,a,i,j,k,cs,g[m][4]);
            if(30.0*z0<kr)
            z0 = kr/30.0;
            const double uplus = (1.0/kappa)*MAX(1.0,log(30.0*(z0/kr)));

            const int d = wall_other(c,cs);
            const double vel = (*vf[c])(i,j,k);
            const double vt = (d!=1 || p->j_dir==1) ? wall_mean(*vf[d],c,d,i,j,k) : 0.0;
            const double ro = 0.5*(a->ro(i,j,k) + a->ro(i+ci,j+cj,k+ck));

            tau[m] = ro*wall_square(vel,vt)/(uplus*uplus)*area;
        }
        });
        
        for(int m=0; m<count; ++m)
        F[c] += tau[m];
    }
}
