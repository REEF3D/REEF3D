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

#include"human_coupling.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include<mpi.h>
#include<cmath>
#include<algorithm>

namespace
{
    // in one sigma column, linear in z, the layers from WL and the bed (as rodtree_coupling_nhflow)
    double column_value(lexer *p, fdm_nhf *d, double *f, int ic, int jc, double z)
    {
        const int marge = increment::marge;
        int &i = increment::i, &j = increment::j, &k = increment::k;
        i = ic; j = jc;
        const double wl = d->WL(i,j), zb = d->bed(i,j);
        if(p->knoz<2 || wl<1.0e-12)
        {
            k = 0;
            return f[IJK];
        }
        if(z<=zb + p->ZP[0+marge]*wl) {k = 0; return f[IJK];}
        for(int kk=0; kk<p->knoz-1; ++kk)
        {
            const double za = zb + p->ZP[kk+marge]*wl, zc = zb + p->ZP[kk+1+marge]*wl;
            if(z<=zc)
            {
                const double w = (z-za)/(zc-za);
                i = ic; j = jc; k = kk;   const double fa = f[IJK];
                k = kk+1;                 const double fb = f[IJK];
                return (1.0-w)*fa + w*fb;
            }
        }
        k = p->knoz-1;
        return f[IJK];
    }
}

// -----------------------------------------------------------------------------------------------------------------
// the ground, the level and the mean velocity of the water of the whole domain, on every rank
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::read_map(lexer *p, fdm_nhf *d, ghostcell *pgc, bool first)
{
    if(first)
    {
        double h = 1.0e20, hy = 1.0e20;
        for(int ii=0; ii<p->knox; ++ii) h = std::min(h,p->DXN[ii+marge]);
        for(int jj=0; jj<p->knoy; ++jj) hy = std::min(hy,p->DYN[jj+marge]);
        h = pgc->globalmin(h); hy = pgc->globalmin(hy);
        hmin = h;

        const double lx = p->global_xmax-p->global_xmin, ly = p->global_ymax-p->global_ymin;
        int nx = std::max(1,int(std::lround(lx/h)));
        int ny = p->j_dir==1 ? std::max(1,int(std::lround(ly/hy))) : 1;
        while(double(nx)*double(ny)>1.0e6) {nx = (nx+1)/2; if(p->j_dir==1) ny = (ny+1)/2;}
        map.size(nx,ny);
        map.x0 = p->global_xmin; map.y0 = p->global_ymin;
        map.dx = lx/nx; map.dy = ly/ny;
        map.slab = p->j_dir==0;
        // sides that let the water out: inflow, outflow, wave generation, beach
        auto open = [](int b) {return b>0 && b<20 && b!=3;};
        map.open[0] = open(p->bcside1); map.open[1] = open(p->bcside4);
        map.open[2] = open(p->bcside3); map.open[3] = open(p->bcside2);
    }

    const size_t n = map.zg.size();
    std::vector<double> b(5*n,0.0);
    const bool ground = first || p->S10>0;

    for(int jj=0; jj<map.ny; ++jj)
    {
        const double y = map.y0+(jj+0.5)*map.dy;
        if(p->j_dir==1 && (y<p->originy || y>=p->endy)) continue;
        for(int ii=0; ii<map.nx; ++ii)
        {
            const double x = map.x0+(ii+0.5)*map.dx;
            if(x<p->originx || x>=p->endx) continue;
            i = std::max(0,std::min(p->posc_i(x),p->knox-1));
            j = p->j_dir==1 ? std::max(0,std::min(p->posc_j(y),p->knoy-1)) : 0;
            const int ic = i, jc = j;
            double *q = &b[5*map.id(ii,jj)];

            const double zb = d->bed(i,j);
            double top = zb;
            // a solid (direct forcing) that stands in the column: its top is the ground
            for(k=0; k<p->knoz; ++k)
            if(p->DF[IJK]==-1) top = std::max(top,zb+p->ZN[KP1]*std::max(d->WL(i,j),0.0));
            if(ground) q[0] = top>zb ? top+1.0 : zb;
            i = ic; j = jc;
            // a building as high as the grid: a column without cells
            if(p->flagslice4[IJ]<0)
            {
                if(ground) q[0] = std::max(zb,p->global_zmax)+1.0;
                continue;
            }
            if(p->wet[IJ]>0 && top<=zb && d->WL(i,j)>1.0e-6)
            {
                double us = 0.0, vs = 0.0;
                for(k=0; k<p->knoz; ++k)
                {
                    us += d->U[IJK]*p->DZN[KP];
                    vs += d->V[IJK]*p->DZN[KP];
                }
                q[1] = 1.0;
                q[2] = zb+d->WL(i,j);
                q[3] = us; q[4] = p->j_dir==1 ? vs : 0.0;
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,b.data(),int(b.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    for(size_t c=0; c<n; ++c)
    {
        const double *q = &b[5*c];
        if(ground) map.zg[c] = q[0];
        map.wet[c] = q[1]>0.5;
        map.zs[c] = q[2]; map.u[c] = q[3]; map.v[c] = q[4];
    }
}

// -----------------------------------------------------------------------------------------------------------------
// the water at the elements and around the persons
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::sample(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    pgc->start4V(p,d->U,10);
    pgc->start4V(p,d->V,11);
    pgc->start4V(p,d->W,12);

    std::fill(sm.begin(),sm.end(),0.0);
    std::fill(rg.begin(),rg.end(),0.0);

    auto mine = [&](double x, double y)
    {
        return x>=p->originx && x<p->endx && (p->j_dir==0 || (y>=p->originy && y<p->endy));
    };

    for(size_t n=0; n<P.size()*ne; ++n)
    {
        const double x = es[NS*n], y = es[NS*n+1], z = es[NS*n+2];
        if(!mine(x,y)) continue;

        // bilinear in the wet columns around the point
        const int i0 = p->posf_i(x), j0 = p->j_dir==1 ? p->posf_j(y) : 0;
        double wa = (p->XP[i0+1+marge]-x)/p->DXP[i0+marge];
        wa = std::max(0.0,std::min(1.0,wa));
        double wb = 1.0;
        if(p->j_dir==1) wb = std::max(0.0,std::min(1.0,(p->YP[j0+1+marge]-y)/p->DYP[j0+marge]));

        double u[3] = {0.0,0.0,0.0}, w = 0.0;
        for(int m=0; m<2; ++m)
        for(int q=0; q<(p->j_dir==1 ? 2 : 1); ++q)
        {
            const double c = (m==0 ? wa : 1.0-wa)*(q==0 ? wb : 1.0-wb);
            i = i0+m; j = j0+q;
            if(c<=0.0 || p->wet[IJ]==0) continue;
            k = p->knoz-1;
            if(p->DF[IJK]<0) continue;
            const int ic = i0+m, jc = j0+q;
            const double wl = d->WL(i,j);
            if(wl<1.0e-4) continue;
            u[0] += c*column_value(p,d,d->U,ic,jc,z);
            u[1] += p->j_dir==1 ? c*column_value(p,d,d->V,ic,jc,z) : 0.0;
            u[2] += c*column_value(p,d,d->W,ic,jc,z);
            w += c;
        }
        if(w>0.01)
        {
            double *b = &sm[4*n];
            b[0] = u[0]/w; b[1] = u[1]/w; b[2] = u[2]/w; b[3] = 1.0;
        }
    }

    // the ring: outside of the kernel of the person's own force
    const double R = std::max(0.60,2.3*hmin);
    for(size_t n=0; n<P.size(); ++n)
    {
        const double xc = es[NS*n*ne], yc = es[NS*n*ne+1];
        const double zp = es[NS*n*ne+2];
        double *r = &rg[NR*n];
        for(int m=0; m<nring; ++m)
        {
            const double ph = 2.0*PI*m/nring;
            const double ex = R*std::cos(ph), ey = p->j_dir==1 ? R*std::sin(ph) : 0.0;
            if(p->j_dir==0 && m%(nring/2)!=0) continue;
            const double x = xc+ex, y = yc+ey;
            if(!mine(x,y)) continue;
            i = std::max(0,std::min(p->posc_i(x),p->knox-1));
            j = p->j_dir==1 ? std::max(0,std::min(p->posc_j(y),p->knoy-1)) : 0;
            k = p->knoz-1;
            if(p->wet[IJ]==0 || p->DF[IJK]<0) continue;
            // not on the other side of a wall
            if(d->bed(i,j)>zp+1.0) continue;
            const double wl = p->ccslipol4(d->WL,x,y);
            const double zs = p->ccslipol4(d->bed,x,y)+wl;
            if(wl<1.0e-4) continue;
            r[0] += 1.0;  r[1] += zs;
            r[2] += ex;   r[3] += ey;
            r[4] += ex*ex; r[5] += ex*ey; r[6] += ey*ey;
            r[7] += zs*ex; r[8] += zs*ey;
        }
    }

    MPI_Allreduce(MPI_IN_PLACE,sm.data(),int(sm.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    MPI_Allreduce(MPI_IN_PLACE,rg.data(),int(rg.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
}

// -----------------------------------------------------------------------------------------------------------------
// the force of the persons on the water, in a stage of the momentum
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha,
                                    double *UH, double *VH, double *WH, slice &WL)
{
    if(!started || !reaction) return;
    if(!C.empty()) cars_forcing(p,d,alpha,UH,VH,WL);

    double Dzk[7];

    for(size_t n=0; n<P.size()*ne; ++n)
    {
        const double *b = &es[NS*n];
        if(b[7]<=0.0) continue;
        const double F2 = b[3]*b[3]+b[4]*b[4]+b[5]*b[5];
        if(F2==0.0) continue;

        const double x = b[0], y = b[1], z = b[2];
        const int ii = p->posc_i(x), jj = p->j_dir==1 ? p->posc_j(y) : 0;
        const int ic = std::max(0,std::min(ii,p->knox-1)), jc = std::max(0,std::min(jj,p->knoy-1));
        const double dx = p->DXN[ic+marge], dy = p->DYN[jc+marge];

        // the response of the water at the element to its own force in this stage, against the drag it feels: implicit
        i = ic; j = jc;
        double dzc = dx;
        if(WL(i,j)>1.0e-6) dzc = std::max(0.02,WL(i,j)/p->knoz);
        const double S = 0.375*0.375*(p->j_dir==1 ? 0.375 : 1.0);
        const double relax = 1.0/(1.0+alpha*p->dt*b[6]*S/(rho*dx*dy*dzc));
        const double f[3] = {-relax*b[3]/rho,-relax*b[4]/rho,-relax*b[5]/rho};

        const int is = std::max(ii-2,0), ie = std::min(ii+2,p->knox-1);
        const int js = p->j_dir==1 ? std::max(jj-2,0) : 0, je = p->j_dir==1 ? std::min(jj+2,p->knoy-1) : 0;

        for(int ia=is; ia<=ie; ++ia)
        {
            i = ia;
            const double Dx = kernel((p->XP[IP]-x)/dx);
            if(Dx==0.0) continue;

            for(int ja=js; ja<=je; ++ja)
            {
                i = ia; j = ja;
                const double Dy = p->j_dir==0 ? 1.0 : kernel((p->YP[JP]-y)/dy);
                if(Dy==0.0 || p->wet[IJ]==0 || WL(i,j)<1.0e-3) continue;

                const double wl = WL(i,j), zb = d->bed(i,j);
                const double zz = std::max(zb,std::min(zb+wl,z));
                // the layer of the element, the kernel over the wet column (nothing lost at the bed and the surface)
                int kc = 0;
                while(kc<p->knoz-1 && zz>zb+p->ZN[kc+1+marge]*wl) ++kc;
                const double dz = p->DZN[kc+marge]*wl;
                const int ks = std::max(kc-3,0), ke = std::min(kc+3,p->knoz-1);
                double sum = 0.0;
                for(k=ks; k<=ke; ++k)
                {
                    Dzk[k-ks] = kernel((zb+p->ZP[KP]*wl-zz)/dz);
                    sum += Dzk[k-ks]*p->DZN[KP]*wl;
                }
                if(sum<1.0e-20) continue;

                const double fac = alpha*p->dt*(Dx/dx)*(Dy/dy)/sum;
                for(k=ks; k<=ke; ++k)
                {
                    if(p->DF[IJK]<0) continue;
                    const double w = fac*Dzk[k-ks];
                    d->U[IJK] += w*f[0];
                    UH[IJK]   += w*f[0]*wl;
                    if(p->j_dir==1)
                    {
                    d->V[IJK] += w*f[1];
                    VH[IJK]   += w*f[1]*wl;
                    }
                    d->W[IJK] += w*f[2];
                    WH[IJK]   += w*f[2]*wl;
                }
            }
        }
    }
}
