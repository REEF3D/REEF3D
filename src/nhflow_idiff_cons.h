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
--------------------------------------------------------------------
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef NHFLOW_IDIFF_CONS_H_
#define NHFLOW_IDIFF_CONS_H_

#include"lexer.h"
#include"fdm_nhf.h"
#include"slice.h"
#include"nhflow_breaking_profile.h"

// The horizontal stresses of the implicit diffusion (nhflow_idiff) in terms of the velocity q = Q/h of a momentum Q = h q:
//
//   h div(nu grad q)  =  d/dx( nu h (dq/dx + sigx dq/dsig) )  +  d/dsig( nu h sigx (dq/dx + sigx dq/dsig) )  + ...
//
// With the gradient of the momentum itself, nu dQ/dx = nu h dq/dx + nu q dh/dx, a uniform current over an uneven bed or
// under a wave had a stress nu q dh/dx: momentum went from deep to shallow water, from the trough of a barred beach to
// the bar. The fluxes are the same for both cells of a face, their sum over the domain is zero.
// The breaking viscosity vb is the exception: Kennedy et al. (2000) define the breaking term on the momentum, d/dx( vb dQ/dx ),
// and its strength belongs to that form. On the horizontal faces vb takes the gradient of Q (wb), as the semi-implicit step
// (nhflow_momentum_SI::hdiffusion_brk).
// Cartesian grid. A face to a dry column or to a cell in a solid (DF < 0) has no exchange over the layers here.
namespace nhflow_idiff_cons
{
// the face to the column (ii,jj): 1 water on the other side
inline bool open(const lexer *p, int i, int j, int k, int ii, int jj)
{
    const int marge = increment::marge;
    const int nb = (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + k-p->kmin;

    return p->DF[nb]>=0 && p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]>0;
}

// depth of the face to the column (ii,jj) over the depth of the column (a,b): the weight of Q(a,b) in nu h dq/dx;
// 0 to a dry column, 1 to a solid (its value is that of A 513)
inline double w(lexer *p, slice &WL, int i, int j, int k, int ii, int jj, int a, int b)
{
    if(open(p,i,j,k,ii,jj))
    return 0.5*(WL(i,j) + WL(ii,jj))/MAX(WL(a,b),p->A544);

    return p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]>0 ? 1.0 : 0.0;
}

// the breaking viscosity of the face to the column (ii,jj) as nhflow_idiff adds it: the mean of the two cells, A 550 1 in the top
// layer only
inline double vbf(lexer *p, fdm_nhf *d, int i, int j, int k, int ii, int jj)
{
    if(p->A550<3 && k!=p->knoz-1)
    return 0.0;

    const double sig = p->ZP[k+increment::marge];
    return 0.5*(nhflow_vbz(p,d,i,j,sig) + nhflow_vbz(p,d,ii,jj,sig));
}

// w with the share vb/nu of the breaking viscosity in the face viscosity nu: that share on Q (weight 1), the rest on q
inline double wb(lexer *p, slice &WL, int i, int j, int k, int ii, int jj, int a, int b, double vb, double nu)
{
    const double v = w(p,WL,i,j,k,ii,jj,a,b);

    if(vb<=0.0 || nu<=0.0 || !open(p,i,j,k,ii,jj))
    return v;

    return v + (1.0 - v)*vb/nu;
}

// depth of the column over the depth of the column (a,b): Q(a,b) as the velocity there times the depth here
inline double r(lexer *p, slice &WL, int i, int j, int a, int b)
{
    // the ghost cell of a corner of the domain has no level
    return WL(a,b)>0.5*p->A544 ? WL(i,j)/MAX(WL(a,b),p->A544) : 1.0;
}

// the mixed terms of one horizontal direction (explicit): di, dj the direction, sg = sigx or sigy, nm, np the viscosity
// of the faces at -1/2 and +1/2, nb, nt that of the layer faces k-1/2 and k+1/2. With A 556 < 1 all four without the breaking
// viscosity (nhflow_vbsig): these terms are explicit, with vb in them noise of the grid scale grew at the bore front
inline double mixed(lexer *p, slice &WL, const double *Q, const double *sg, int i, int j, int k,
                    int di, int dj, double dp, double dm, double dn, double nm, double np, double nb, double nt)
{
    const int marge = increment::marge;
    const int s = di*p->jmax*p->kmax + dj*p->kmax;
    const int c = IJK;
    const int sf = di*p->jmax*p->kmaxF + dj*p->kmaxF;
    const int f = FIJK;

    const double h0 = MAX(WL(i,j),p->A544);
    const double hp = MAX(WL(i+di,j+dj),p->A544);
    const double hm = MAX(WL(i-di,j-dj),p->A544);

    const bool op = open(p,i,j,k,i+di,j+dj);
    const bool om = open(p,i,j,k,i-di,j-dj);

    // dq/dsig in the layer from the water on its two sides: the ghost cells of the bed and of the surface hold the wall
    // condition, not a gradient
    const int kb = (k==0) ? 0 : 1;
    const int kt = (k==p->knoz-1) ? 0 : 1;
    const double dz = kb*p->DZP[KM1] + kt*p->DZP[KP];
    double val = 0.0;

    // d/dx( nu h sigx dq/dsig )
    if(kb+kt>0)
    {
    const double e0 = (Q[c+kt]-Q[c-kb])/(h0*dz);

    if(op)
    val += np*0.5*(h0+hp)*0.25*(sg[f]+sg[f+1]+sg[f+sf]+sg[f+sf+1])*0.5*(e0 + (Q[c+s+kt]-Q[c+s-kb])/(hp*dz))/dn;

    if(om)
    val -= nm*0.5*(h0+hm)*0.25*(sg[f]+sg[f+1]+sg[f-sf]+sg[f-sf+1])*0.5*(e0 + (Q[c-s+kt]-Q[c-s-kb])/(hm*dz))/dn;
    }

    // d/dsig( nu h sigx dq/dx ), no stress through the bed and the surface but the friction
    for(int m=0;m<2;++m)
    {
        if((m==0 && k==0) || (m==1 && k==p->knoz-1))
        continue;

        const int kk = (m==0) ? -1 : 1;
        double g = 0.0;

        for(int q=0;q<2;++q)
        {
            const int l = c + q*kk;

            if(op && om)
            g += 0.5*(Q[l+s]/hp - Q[l-s]/hm)/(dp+dm);

            if(op && !om)
            g += 0.5*(Q[l+s]/hp - Q[l]/h0)/(2.0*dp);

            if(om && !op)
            g += 0.5*(Q[l]/h0 - Q[l-s]/hm)/(2.0*dm);
        }

        val += (m==0 ? -nb*sg[f] : nt*sg[f+1])*h0*g/p->DZN[KP];
    }

    return val;
}
}

#endif
