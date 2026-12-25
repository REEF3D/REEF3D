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

#ifndef CFD_AMR_COLUMN_H_
#define CFD_AMR_COLUMN_H_

#include<cmath>
#include"lexer.h"
#include"field.h"
#include"increment.h"
#include"heaviside.h"
#include"interface_width.h"
#include"cell_index.h"

// CFD mesh refinement, the hydrostatic columns of a patch edge (cfd_amr::pr_hydro,
// cfd_amr::restrict_press_hydro): the weight between the centre of the fine cell under the plane on
// top of a patch and the centre of the coarse cell above it (cell ktop of column (i,j) of the coarse
// grid q with the level set phi),
//
//     T = P_f(z_f) - P_c(z_C),
//
// with P_c the discrete hydrostatic pressure of the coarse grid (its face densities, the interface
// width of its level) and P_f that of the fine grid (half the spacing, half the interface width),
// both measured from one height at which the two grids have the same fluid.
//
// Every level smears the free surface over F 45 of its own cells, so inside the interface band of the
// coarse grid P_c and P_f differ (tens of Pa per metre of spacing).  The two columns of a patch then
// have to hang on one reference that does not depend on the patch: with the two taken as equal at the
// plane on top of each patch, or tied across that plane with the density of its face, the difference
// at the plane went into the pressure of the patch.  One patch alone takes that as a constant.  Two
// patches of a level with their tops at different heights (a patch stacked on a part of another one,
// as around a rising body) cannot: still water moved at 0.3 to 2.6 m/s wherever the lower top lay
// inside the band (validation CFD AMR speed/21, 33, 34).
//
// The fine grid above the plane is the coarse column at half the spacing: the level set at the
// centres of the coarse cells and at the faces between them (a distance, linear between the centres),
// with half the width.  The reference: up from cell ktop to the first cell in the air, as far as the
// grid reaches; else down to the first cell in the water.  A cell ktop in one fluid is its own
// reference.  same: one fluid from the fine cell to the coarse cell, T is the weight of that fluid (the
// caller keeps the weight of the face of the patch edge there, the same number).  wgt: the share of this
// anchor against the one the caller had (1 under a surface that crosses the column, 0 and false for a
// surface along it).
// false: no reference within reach (a wall, the end of the grid of this rank); the caller keeps the
// start it had.
inline bool cfd_amr_column_shift(lexer *q, field &phi, int i, int j, int ktop, double g, double &T, bool &same, double &wgt)
{
    const int marge = increment::marge;
    const int m = q->margin;
    // (the widths read one cell around)
    const int klo = -m+1, khi = q->knoz+m-2;
    if(ktop-1<klo || ktop>khi || i<-m+1 || i>q->knox+m-2 || (q->j_dir==1 && (j<-m+1 || j>q->knoy+m-2)))
    return false;
    if(q->flag4[cell_index(q,i,j,ktop)]<=0 || q->flag4[cell_index(q,i,j,ktop-1)]<=0)
    return false;

    auto rho = [&](double ph, double e) { const double H = heaviside(ph,e); return q->W1*H + q->W3*(1.0-H); };
    auto wd = [&](int k) { return interface_width(q,phi,i,j,k); };
    // between the centres of the cells k and k+1: the coarse face less the fine cells and faces
    auto pair = [&](int k) -> double
    {
        const double a = phi(i,j,k), b = phi(i,j,k+1), ab = 0.5*(a+b);
        const double wa = wd(k), wb = wd(k+1), wab = 0.5*(wa+wb);
        const double da = q->DZN[k+marge], db = q->DZN[k+1+marge];
        return g*rho(ab,wab)*q->DZP[k+marge]
             - g*(rho(a,0.5*wa)*0.25*da + rho(ab,0.5*wab)*0.25*(da+db) + rho(b,0.5*wb)*0.25*db);
    };

    // the fine cells from z_f up to z_C: the fine face in the plane and half a fine cell
    const double pm = phi(i,j,ktop-1), p0 = phi(i,j,ktop);
    const double w0 = wd(ktop);
    const double dm = q->DZN[ktop-1+marge], d0 = q->DZN[ktop+marge];
    const double wpl = 0.25*(wd(ktop-1)+w0);
    const double Wf = g*rho(0.5*(pm+p0),wpl)*0.25*(dm+d0) + g*rho(p0,0.5*w0)*0.25*d0;

    // one fluid from the fine cell to the coarse cell: T is its weight
    same = (fabs(p0)>=w0 && fabs(0.5*(pm+p0))>=wpl && ((p0>0.0)==(pm+p0>0.0)));

    // a free surface that runs along the column (the front of a dam break through the top of a patch)
    // has no height at which the column leaves it: the weight 1 for a surface up to 37 degrees from
    // the horizontal (|n_z| >= 0.8), 0 from 53 degrees (|n_z| <= 0.6)
    wgt = 1.0;
    if(!same)
    {
        const double nx = (phi(i+1,j,ktop)-phi(i-1,j,ktop))/(q->DXP[i+marge]+q->DXP[i-1+marge]);
        const double ny = q->j_dir==1 ? (phi(i,j+1,ktop)-phi(i,j-1,ktop))/(q->DYP[j+marge]+q->DYP[j-1+marge]) : 0.0;
        const double nz = (phi(i,j,ktop+1)-phi(i,j,ktop-1))/(q->DZP[ktop+marge]+q->DZP[ktop-1+marge]);
        const double g2 = nx*nx + ny*ny + nz*nz;
        wgt = g2>1.0e-20 ? (fabs(nz)/sqrt(g2) - 0.6)/0.2 : 0.0;
        wgt = wgt<0.0 ? 0.0 : (wgt>1.0 ? 1.0 : wgt);
        if(!(wgt>0.0))
        return false;
    }

    // P_c - P_f at z_C
    double del = 0.0;
    if(fabs(p0)<w0)
    {
        bool found = false;
        // up to the air
        for(int k=ktop; k+1<=khi && k<ktop+8; ++k)
        {
            if(q->flag4[cell_index(q,i,j,k+1)]<=0)
            break;
            del += pair(k);
            if(phi(i,j,k+1)<=-wd(k+1))
            {
                found = true;
                break;
            }
        }
        // down to the water
        if(!found)
        {
            del = 0.0;
            for(int k=ktop-1; k>=klo && k>ktop-9; --k)
            {
                if(q->flag4[cell_index(q,i,j,k)]<=0)
                break;
                del -= pair(k);
                if(phi(i,j,k)>=wd(k))
                {
                    found = true;
                    break;
                }
            }
        }
        if(!found)
        return false;
    }

    T = Wf - del;
    // (a level set that is not a number in a cell around the column: the start the caller had)
    return std::isfinite(T);
}

#endif
