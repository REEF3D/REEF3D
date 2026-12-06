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

#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"reinidisc_f.h"

// fixed_interface: cells with a sign change to a neighbour keep L=0 (6DOF / topo / solid level sets)
reinidisc_f::reinidisc_f(lexer *p, bool fixed_interface, double tie) :  ddweno_nug(p), fixed_interface(fixed_interface), tie(tie)
{
}

reinidisc_f::~reinidisc_f()
{
}

// ipol 5: fluid cells (LOOP), ipol 4 and 6: all cells (BASELOOP)
void reinidisc_f::start(lexer *p, fdm *a, ghostcell *pgc, field &f, field &L, int ipol)
{	
    BASELOOP
    L.V[IJK] = 0.0;
    
	if(ipol==5)
    LOOP
    disc(p,a,pgc,f,L);
	
	if(ipol==4 || ipol==6)
    BASELOOP
    disc(p,a,pgc,f,L);
}

void reinidisc_f::start_mask(lexer *p, fdm *a, ghostcell *pgc, field &f, field &L, const unsigned char *m)
{
    BASELOOP
    {
        L.V[IJK] = 0.0;

        if(m[IJK])
        disc(p,a,pgc,f,L);
    }
}

void reinidisc_f::start_box(lexer *p, fdm *a, ghostcell *pgc, field &f, field &L, const int *b)
{
    for(i=b[0]; i<b[1]; ++i)
    for(j=b[2]; j<b[3]; ++j)
    for(k=b[4]; k<b[5]; ++k)
    {
        L.V[IJK] = 0.0;

        if(p->flag4[IJK]>0)
        disc(p,a,pgc,f,L);
    }
}

void reinidisc_f::stage(lexer *p, fdm *a, ghostcell *pgc, field &f0, field &fs, field &fo, field &dt, int s, const unsigned char *m)
{
    if(s==0)
    BASELOOP
    {
        const double Lv = (m==nullptr || m[IJK]) ? lval(p,a,fs) : 0.0;
        fo.V[IJK] = f0.V[IJK] + dt.V[IJK]*Lv;
    }

    if(s==1)
    BASELOOP
    {
        const double Lv = (m==nullptr || m[IJK]) ? lval(p,a,fs) : 0.0;
        fo.V[IJK] = 0.75*f0.V[IJK] + 0.25*fs.V[IJK] + 0.25*dt.V[IJK]*Lv;
    }

    if(s==2)
    BASELOOP
    {
        const double Lv = (m==nullptr || m[IJK]) ? lval(p,a,fs) : 0.0;
        fo.V[IJK] = (1.0/3.0)*f0.V[IJK] + (2.0/3.0)*fs.V[IJK] + (2.0/3.0)*dt.V[IJK]*Lv;
    }
}

void reinidisc_f::disc(lexer *p, fdm *a, ghostcell *pgc, field &f, field &L)
{
    L.V[IJK] = lval(p,a,f);
}

namespace
{
// The WENO5-HJ derivative of one direction from its five divided differences: the arithmetic of
// ddweno_nug::ddwenox/y/z (weno_nug_func: is_min/is_max, weight_min/weight_max and the sum), on local
// variables and with the rows of the coefficient tables of the index taken once.
// up: 0 the stencil of uw > 0 (rows 0..2 of the tables), 3 that of uw < 0 (rows 3..5)
inline __attribute__((always_inline)) double hj5(double *const *const qf, const double *const cf, double *const *const isf, const int up,
                  const double q1, const double q2, const double q3, const double q4, const double q5,
                  const double psi, const double epsilon, const int wtype, const double teno_ct)
{
    const double dq12 = q1 - q2;
    const double dq23 = q2 - q3;
    const double dq32 = q3 - q2;
    const double dq34 = q3 - q4;
    const double dq43 = q4 - q3;
    const double dq54 = q5 - q4;

    const double *const s1 = isf[up], *const s2 = isf[up+1], *const s3 = isf[up+2];
    const double is1 = s1[0]*dq54*dq54 + s1[1]*(dq54)*(dq34) + s1[2]*dq34*dq34;
    const double is2 = s2[0]*dq23*dq23 + s2[1]*(dq43)*(dq23) + s2[2]*dq43*dq43;
    const double is3 = s3[0]*dq12*dq12 + s3[1]*(dq32)*(dq12) + s3[2]*dq32*dq32;

    const double c1 = cf[up], c2 = cf[up+1], c3 = cf[up+2];
    double w1,w2,w3;
    if(wtype!=0)
    weno_weights_zt(wtype,teno_ct,psi,c1,c2,c3,is1,is2,is3,w1,w2,w3);
    else
    {
        const double is1_psi = is1 + psi;
        const double is2_psi = is2 + psi;
        const double is3_psi = is3 + psi;
        const double a1 = is1_psi*is1_psi;
        const double a2 = is2_psi*is2_psi;
        const double a3 = is3_psi*is3_psi;
        const double sum = c1/a1 + c2/a2 + c3/a3;
        w1 = c1/(epsilon + a1*sum);
        w2 = c2/(epsilon + a2*sum);
        w3 = c3/(epsilon + a3*sum);
    }

    if(up==0)
    return w1*(q4 + qf[0][0]*(q3-q4) - qf[0][1]*(q5-q4))

         + w2*(q3 + qf[1][0]*(q4-q3) - qf[1][1]*(q2-q3))

         + w3*(q2 + qf[2][0]*(q1-q2) + qf[2][1]*(q3-q2));

    return w1*(q4 + qf[3][0]*(q3-q4) + qf[3][1]*(q5-q4))

         + w2*(q3 + qf[4][0]*(q2-q3) - qf[4][1]*(q4-q3))

         + w3*(q2 + qf[5][0]*(q3-q2) - qf[5][1]*(q1-q2));
}

// The derivative of one direction of the reinitialisation: the upwind choice of reinidisc_f::disc and
// the WENO5-HJ derivative on that side.  F: the field at the cell, st: the stride of the direction,
// D: the spacings DXP/DYP/DZP at the index of the cell.  The two one-sided differences of the cell are
// two of the five of either stencil and are divided once.
inline __attribute__((always_inline)) double dir5(const double *const F, const long st, const double *const D,
                   double *const *const qf, const double *const cf, double *const *const isf,
                   const double lsSig, const double tie,
                   const double psi, const double epsilon, const int wtype, const double teno_ct)
{
    const double dm = (F[0]-F[-st])/D[-1];
    const double dp = (F[st]-F[0])/D[0];

    const double xmin  = fabs(dm)<tie ? 0.0 : dm;
    const double xplus = fabs(dp)<tie ? 0.0 : dp;

    double g=0.0;

    if(xmin*lsSig>0.0 && xplus*lsSig>-xmin*lsSig)
    g = hj5(qf,cf,isf,0,
            (F[-2*st]-F[-3*st])/D[-3], (F[-st]-F[-2*st])/D[-2], dm, dp, (F[2*st]-F[st])/D[1],
            psi,epsilon,wtype,teno_ct);

    if(xplus*lsSig<0.0 && xmin*lsSig<-xplus*lsSig)
    g = hj5(qf,cf,isf,3,
            (F[-st]-F[-2*st])/D[-2], dm, dp, (F[2*st]-F[st])/D[1], (F[3*st]-F[2*st])/D[2],
            psi,epsilon,wtype,teno_ct);

    if(xplus*lsSig>0.0 && xmin*lsSig<0.0)
    g = 0.0;

    return g;
}
}

// L of the cell i,j,k; 0 where fixed_interface keeps the cell.
// The values are bitwise those of the former disc with ddweno_nug::ddwenox/y/z; the cell is worked out
// on local variables (dir5, hj5 above).
double reinidisc_f::lval(lexer *p, fdm *a, field &f)
{
    const long sI = (long)p->jmax*p->kmax, sJ = p->kmax;
    const double *const F = f.V + (IJK);

    if(fixed_interface)
    if(!((F[0]>=0.0 && F[sI]>=0.0 && F[-sI]>=0.0 && F[sJ]>=0.0 && F[-sJ]>=0.0 && F[1]>=0.0 && F[-1]>=0.0)
	|| (F[0]<0.0  && F[sI]<0.0  && F[-sI]<0.0  && F[sJ]<0.0  && F[-sJ]<0.0   && F[1]<0.0  && F[-1]<0.0)))
    return 0.0;

    const double lsv = F[0];

    // lsv/sqrt(lsv*lsv): the sign, exactly (the square root of a rounded square is the absolute value)
    const double lsSig = (fabs(lsv)<1.0e-8) ? 1.0 : (lsv<0.0 ? -1.0 : 1.0);

    const double dx = dir5(F,sI,p->DXP+IP,qfx[IP][0],cfx[IP][0],isfx[IP][0],lsSig,tie,psi,epsilon,wtype,teno_ct);

    const double dy = (p->j_dir==1) ? dir5(F,sJ,p->DYP+JP,qfy[JP][0],cfy[JP][0],isfy[JP][0],lsSig,tie,psi,epsilon,wtype,teno_ct) : 0.0;

    const double dz = dir5(F,1,p->DZP+KP,qfz[KP][0],cfz[KP][0],isfz[KP][0],lsSig,tie,psi,epsilon,wtype,teno_ct);

    const double dnorm = sqrt(dx*dx + dy*dy + dz*dz);

    const double deltax = (p->j_dir==0) ? (1.0/2.0)*(p->DXN[IP] + p->DZN[KP]) : (1.0/3.0)*(p->DXN[IP] + p->DYN[JP] + p->DZN[KP]);

    double sign = lsv/sqrt(lsv*lsv + dnorm*dnorm*deltax*deltax);

    if(sign!=sign)
    sign=1.0;

    return -(sign*dnorm - sign);
}
