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

#include"hydro_sflow_leaves.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include<cmath>

hydro_sflow_leaves::hydro_sflow_leaves(lexer *p) : G(p), M(p), c(p), h(p), qx(p), qy(p)
{
}

void hydro_sflow_leaves::ini(lexer *p, fdm2D *b, ghostcell *pgc, double c0, const hydro_raster *map, const std::vector<tree> &trees)
{
    // the mass flux of the continuity, as the suspended load
    if(b->FEacc_x==nullptr)
    {
        b->FEacc_x = new slice1(p);
        b->FEacc_y = new slice2(p);
    }

    std::vector<tree> tr = trees;

    for(tree &t : tr)
    p->XYin(t.x,t.y);

    SLICELOOP4
    {
        const double x = p->XP[IP], y = p->YP[JP];
        double v = c0;

        if(map!=nullptr)
        {
            double xw = x, yw = y;
            p->XYout(xw,yw);

            if(!map->at(xw,yw,v))
            v = 0.0;
        }

        for(const tree &t : tr)
        if((x-t.x)*(x-t.x)+(y-t.y)*(y-t.y)<=t.R*t.R)
        v += t.c;

        G(i,j) = v>0.0 ? v : 0.0;
        M(i,j) = 0.0;
    }
}

double hydro_sflow_leaves::total(lexer *p, ghostcell *pgc, slice4 &f)
{
    double s = 0.0;

    SLICELOOP4
    s += f(i,j)*p->cellarea(i,j);

    return pgc->globalsum(s);
}

void hydro_sflow_leaves::step(lexer *p, fdm2D *b, ghostcell *pgc, const std::vector<char> &drawn)
{
    const double dt = p->dt;
    double mov = 0.0;

    SLICELOOP4
    mov = MAX(mov,M(i,j));

    mov = pgc->globalmax(mov);

    // the discharges of the step per width [m2/s], none through walls
    if(mov>0.0 && b->FEacc_step==p->count)
    {
        for(i=-1; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        {
            const bool W = i+p->origin_i==-1, E = i+p->origin_i==p->gknox-1;
            const bool wall = (!W && p->flagslice4[IJ]<0) || (!E && p->flagslice4[Ip1J]<0);
            qx(i,j) = wall ? 0.0 : (*b->FEacc_x)(i,j);
        }

        for(i=0; i<p->knox; ++i)
        for(j=-1; j<p->knoy; ++j)
        {
            const bool S = j+p->origin_j==-1, N = j+p->origin_j==p->gknoy-1;
            const bool wall = p->j_dir==0 || (!S && p->flagslice4[IJ]<0) || (!N && p->flagslice4[IJp1]<0);
            qy(i,j) = wall ? 0.0 : (*b->FEacc_y)(i,j);
        }

        // c = M/h at the end of the step, upwind: (h + dt sum q_out) c = M + dt sum q_in c_upwind. Sweeps in alternating
        // directions follow the water; the leaves are then moved by the fluxes of c, conserved whatever is left of the iteration
        SLICELOOP4
        {
            h(i,j) = MAX(b->WL(i,j),1.0e-6);
            c(i,j) = M(i,j)/h(i,j);
        }
        pgc->gcsl_start4(p,c,1);

        auto relax = [&]()
        {
            const double w = qx(i-1,j), e = qx(i,j), s = qy(i,j-1), n = qy(i,j);
            const bool W = i+p->origin_i==0, E = i+p->origin_i==p->gknox-1, S = j+p->origin_j==0, N = j+p->origin_j==p->gknoy-1;
            const double rx = dt/p->DXN[IP], ry = dt/p->DYN[JP];

            const double out = rx*(MAX(e,0.0)+MAX(-w,0.0)) + ry*(MAX(n,0.0)+MAX(-s,0.0));
            const double in = rx*((W ? 0.0 : MAX(w,0.0)*c(i-1,j)) + (E ? 0.0 : MAX(-e,0.0)*c(i+1,j)))
                            + ry*((S ? 0.0 : MAX(s,0.0)*c(i,j-1)) + (N ? 0.0 : MAX(-n,0.0)*c(i,j+1)));
            const double v = (M(i,j)+in)/(h(i,j)+out), d = fabs(v-c(i,j))*h(i,j);
            c(i,j) = v;
            return d;
        };

        for(int it=0; it<200; ++it)
        {
            double d = 0.0;

            for(int q=0; q<p->knox*p->knoy; ++q)
            {
                const int a = q/p->knoy, e = q%p->knoy;
                i = (it&1) ? p->knox-1-a : a;
                j = (it&2) ? p->knoy-1-e : e;

                if(p->flagslice4[IJ]>0)
                {
                    const double r = relax();       // MAX is a macro
                    d = MAX(d,r);
                }
            }
            pgc->gcsl_start4(p,c,1);

            if(pgc->globalmax(d)<=1.0e-12*mov)
            break;
        }

        double lost = 0.0;

        SLICELOOP4
        {
            const bool W = i+p->origin_i==0, E = i+p->origin_i==p->gknox-1, S = j+p->origin_j==0, N = j+p->origin_j==p->gknoy-1;
            auto flux = [](double q, double up, double low, bool outer_up, bool outer_low)
            {
                return q>0.0 ? (outer_up ? 0.0 : q*up) : (outer_low ? 0.0 : q*low);
            };
            const double w = flux(qx(i-1,j),W ? 0.0 : c(i-1,j),c(i,j),W,false), e = flux(qx(i,j),c(i,j),E ? 0.0 : c(i+1,j),false,E);
            const double s = flux(qy(i,j-1),S ? 0.0 : c(i,j-1),c(i,j),S,false), n = flux(qy(i,j),c(i,j),N ? 0.0 : c(i,j+1),false,N);

            M(i,j) = MAX(M(i,j) - dt*((e-w)/p->DXN[IP] + (n-s)/p->DYN[JP]),0.0);
            lost += dt*((W ? MAX(-w,0.0) : 0.0) + (E ? MAX(e,0.0) : 0.0))*p->DYN[JP]
                  + dt*((S ? MAX(-s,0.0) : 0.0) + (N ? MAX(n,0.0) : 0.0))*p->DXN[IP];
        }
        Lout += pgc->globalsum(lost);
    }

    // lift and settle
    SLICELOOP4
    {
        const double w = b->WL(i,j), u = w>1.0e-6 ? sqrt(b->UH(i,j)*b->UH(i,j)+b->VH(i,j)*b->VH(i,j))/w : 0.0;

        if((w>hlift && u>ulift) || drawn[(size_t)i*p->knoy+j])
        {
            M(i,j) += G(i,j);
            G(i,j) = 0.0;
        }

        else
        {
            G(i,j) += M(i,j);
            M(i,j) = 0.0;
        }
    }
}
