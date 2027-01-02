/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef NHFLOW_BODYFLUX_FIXED_H_
#define NHFLOW_BODYFLUX_FIXED_H_

// A floating body (X 15 11) beside fixed solids with open cell faces (nhflow_forcing_open.cpp) in one run: d->openship.
//
// Both methods describe their walls with the same arrays (nhflow_bodyflux.h): the open parts d->MBETA, MBX, MBY, MBZ, the
// velocity of the wall in the closed part FBUX, FBUY, FBWZ, the columns near it FBNEAR, the change of the cell velocities by the
// forcing FBDU, FBDV. The fixed solids set them once, the body in every stage for the whole grid. Here the open parts of the
// fixed solids are kept (d->QMB, QMX, QMY, one value per column: they stand in the whole depth) and put together with those of
// the body after every call of its kernel (sixdof_obj_nhflow::forcing_kernel_fraction). With the open part s that the body
// leaves and q that the fixed solid leaves:
//
//      b = s + q - 1          open part of the face, of the cell
//      u_b = u_body h         h = (1 - s)/(1 - b) the share of the body in the closed part (d->HSX, HSY, HSZ): (1 - b) u_b =
//                             (1 - s) u_body, the part of the fixed solid is at rest. The fluxes stay as they are
//
// A face or cell that both cut and that is open by less than facemin is closed.
// Who needs the body alone takes d->HMB (the open part of the cells that it leaves): the added mass, the columns that the hull
// covers (nhflow_fsf_body), the surface term of the flux.

#include"nhflow_bodyflux.h"
#include<algorithm>
#include<vector>

namespace nhflow_bodyflux
{
    const double facemin = 0.02;
    
    // the open part and the share of the body in the closed part
    inline double with_fixed(double s, double q, double bmin, double &h)
    {
        h = 1.0;
        
        if(q>=1.0)
        return s;
        
        if(s>=1.0)
        {
        h = 0.0;
        return q;
        }
        
        double b = s + q - 1.0;
        
        if(b<facemin)
        b = bmin;
        
        h = q<=bmin ? 0.0 : MIN((1.0-s)/(1.0-b),1.0);
        
        return b;
    }
    
    // once, after the open parts of the fixed solids are in d->MBETA, MBX, MBY, d->LSFIX and d->FBNEAR (open_faces_ini). B: the
    // open part of the columns with its ghost columns
    inline void keep_fixed(lexer *p, fdm_nhf *d, slice &B, double bmin)
    {
        int i,j,k;
        const int marge = increment::marge;
        const int n2 = p->imax*p->jmax;
        const int n = n2*(p->kmax+2);
        
        d->openship = true;
        
        p->Darray(d->QMB,n2);
        p->Darray(d->QMX,n2);
        p->Darray(d->QMY,n2);
        p->Iarray(d->QNEAR,n2);
        p->Iarray(d->HNEAR,n2);
        
        for(double **a : {&d->HMB,&d->HSX,&d->HSY,&d->HSZ,&d->LSALL})
        p->Darray(*a,n);
        
        for(int q=0; q<n2; ++q)
        {
        d->QMB[q] = MAX(B.V[q],bmin);
        d->QMX[q] = d->QMY[q] = 1.0;
        d->QNEAR[q] = d->FBNEAR[q];
        d->HNEAR[q] = 0;
        }
        
        for(int q=0; q<n; ++q)
        {
        d->HMB[q] = 1.0;
        d->HSX[q] = d->HSY[q] = d->HSZ[q] = 0.0;
        d->LSALL[q] = d->LSFIX[q];
        }
        
        k = 0;
        
        ILOOP
        JLOOP
        {
        d->QMX[IJ] = d->MBX[IJK];
        d->QMY[IJ] = d->MBY[IJK];
        }
    }
    
    // after the kernel of the body: its open parts, velocities and columns are in the arrays
    inline void add_fixed(lexer *p, fdm_nhf *d, ghostcell *pgc, double bmin)
    {
        int i,j,k;
        const int marge = increment::marge;
        const int n2 = p->imax*p->jmax;
        
        std::copy(d->MBETA,d->MBETA+n2*(p->kmax+2),d->HMB);
        
        LOOP
        {
            d->MBETA[IJK] = d->MBZ[IJK] = with_fixed(d->HMB[IJK],d->QMB[IJ],bmin,d->HSZ[IJK]);
            d->MBX[IJK] = with_fixed(d->MBX[IJK],d->QMX[IJ],bmin,d->HSX[IJK]);
            d->MBY[IJK] = with_fixed(d->MBY[IJK],d->QMY[IJ],bmin,d->HSY[IJK]);
            
            d->FBWZ[IJK] *= d->HSZ[IJK];
            d->FBUX[IJK] *= d->HSX[IJK];
            d->FBUY[IJK] *= d->HSY[IJK];
            
            d->LSALL[IJK] = MIN(d->LSFIX[IJK],d->FB[IJK]);
        }
        
        // no pressure at the nodes between two closed cells
        LOOP
        if(k>0 && d->MBZ[IJK]<=bmin && d->MBZ[IJKm1]<=bmin)
        d->P[FIJK] = 0.0;
        
        for(double *a : {d->MBETA,d->MBZ,d->MBX,d->MBY,d->FBWZ,d->FBUX,d->FBUY,d->LSALL})
        pgc->start4V(p,a,1);
        
        // the walls of the domain at the lower end of x and y, as in the kernel
        LOOP
        {
            if(p->flag4[Im1JK]<0)
            {
            d->MBX[Im1JK] = 1.0;
            d->FBUX[Im1JK] = 0.0;
            }
            
            if(p->flag4[IJm1K]<0)
            {
            d->MBY[IJm1K] = 1.0;
            d->FBUY[IJm1K] = 0.0;
            }
        }
        
        for(int q=0; q<n2; ++q)
        {
        d->HNEAR[q] = d->FBNEAR[q];
        d->FBNEAR[q] = (d->HNEAR[q]==1 || d->QNEAR[q]==1) ? 1 : d->HNEAR[q];
        }
    }
    
    // Loads on the body: the columns inside a fixed solid hold no water and no pressure, but the samples off the hull
    // (sixdof_obj_nhflow::force_calc_stl, up to two cells, and the columns around the sample) reach them in a narrow gap. For the
    // loads they get the values of the nearest water columns, up to three columns away (dp/dn = 0 at the wall, as the ghost
    // columns at the walls of the domain), and afterwards their own back. Only from columns of the water, not from filled ones:
    // the same on every partition.
    class fixed_fill
    {
    public:
        fixed_fill(lexer *pp, fdm_nhf *d, slice &WLL, double *PP, bool level) : p(pp), WL(WLL), eta(d->eta), P(PP)
        {
            if(!d->openship)
            return;
            
            int i,j;
            const int marge = increment::marge;
            const int m = 3;
            const int nz = p->knoz+1;
            
            auto water = [&](int ii, int jj)
            {
                const int gi = ii+p->origin_i, gj = jj+p->origin_j;
                return gi>=0 && gi<p->gknox && gj>=0 && gj<p->gknoy && d->QMB[(ii-p->imin)*p->jmax + jj-p->jmin]>bopen;
            };
            
            std::vector<column> C;
            
            ILOOP
            JLOOP
            if(fixed_column(d,IJ))
            {
                int best = 1000;
                
                for(int a=-m; a<=m; ++a)
                for(int b=-m; b<=m; ++b)
                if(a*a+b*b<best && water(i+a,j+b))
                best = a*a+b*b;
                
                if(best==1000)
                continue;
                
                column c;
                c.q = IJ;
                c.eta = c.wl = 0.0;
                c.P.assign(nz,0.0);
                int n=0;
                
                for(int a=-m; a<=m; ++a)
                for(int b=-m; b<=m; ++b)
                if(a*a+b*b==best && water(i+a,j+b))
                {
                    const int q2 = (i+a-p->imin)*p->jmax + j+b-p->jmin;
                    c.eta += eta.V[q2];
                    c.wl += WL.V[q2] + d->bed.V[q2];
                    
                    for(int kk=0; kk<nz; ++kk)
                    c.P[kk] += P[q2*p->kmaxF + kk-p->kmin];
                    
                    ++n;
                }
                
                c.eta /= n;
                c.wl = c.wl/n - d->bed.V[c.q];
                
                for(double &x : c.P)
                x /= n;
                
                C.push_back(c);
            }
            
            // now the values of the water in, those of the solid kept
            for(column &c : C)
            {
                column o;
                o.q = c.q;
                o.eta = eta.V[c.q];
                o.wl = WL.V[c.q];
                o.P.assign(P + c.q*p->kmaxF - p->kmin,P + c.q*p->kmaxF - p->kmin + nz);
                
                for(int kk=0; kk<nz; ++kk)
                P[c.q*p->kmaxF + kk-p->kmin] = c.P[kk];
                
                if(level)
                {
                    eta.V[c.q] = c.eta;
                    WL.V[c.q] = c.wl;
                    o.Z.assign(p->ZSN + c.q*p->kmaxF,p->ZSN + (c.q+1)*p->kmaxF);
                    
                    for(int kk=0; kk<nz; ++kk)
                    p->ZSN[c.q*p->kmaxF + kk-p->kmin] = p->ZN[kk+marge]*c.wl + d->bed.V[c.q];
                }
                
                old.push_back(o);
            }
        }
        
        void restore()
        {
            for(column &o : old)
            {
                std::copy(o.P.begin(),o.P.end(),P + o.q*p->kmaxF - p->kmin);
                
                if(!o.Z.empty())
                {
                eta.V[o.q] = o.eta;
                WL.V[o.q] = o.wl;
                std::copy(o.Z.begin(),o.Z.end(),p->ZSN + o.q*p->kmaxF);
                }
            }
            
            old.clear();
        }
        
        ~fixed_fill() {restore();}
        
    private:
        struct column {int q; double eta,wl; std::vector<double> P,Z;};
        
        lexer *p;
        slice &WL,&eta;
        double *P;
        std::vector<column> old;
    };
}

#endif
