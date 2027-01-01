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

#include"lexer.h"
#include"host_threads.h"
#include"fdm.h"
#include"ghostcell.h"
#include"reinidisc_f.h"
#include"cell_index.h"
#include<Eigen/Dense>

// fixed_interface: cells with a sign change to a neighbour keep L=0 (6DOF / topo / solid level sets)
reinidisc_f::reinidisc_f(lexer *p, bool fixed_interface, double tie) :  ddweno_nug(p), fixed_interface(fixed_interface), tie(tie)
{
}

reinidisc_f::~reinidisc_f()
{
}

// The cells of a column from the first to the last one that want(k) takes, in one row (lrow); out(L) for those it
// takes, with k at the cell
template<class W, class O>
inline void reinidisc_f::column(lexer *p, field &f, int k0, int k1, const W &want, const O &out)
{
    while(k0<k1 && !want(k0))
    ++k0;

    while(k1>k0 && !want(k1-1))
    --k1;

    if(k0>=k1)
    return;

    lrow(p,f,k0,k1);

    for(k=k0; k<k1; ++k)
    if(want(k))
    out(rL[k-k0]);
}

// ipol 5: fluid cells (LOOP), ipol 4 and 6: all cells (BASELOOP)
void reinidisc_f::start(lexer *p, fdm *a, ghostcell *pgc, field &f, field &L, int ipol)
{	
    BASELOOP
    L.V[IJK] = 0.0;

    if(ipol!=4 && ipol!=5 && ipol!=6)
    return;

    const int lim = (ipol==5) ? 0 : OBJ_FLAG;

    row_begin(p);

    ILOOP
    JLOOP
    column(p,f,0,p->knoz,[&](int kk){ return p->flag4[cell_index(p,i,j,kk)]>lim; },[&](double Lv){ L.V[IJK] = Lv; });
}

void reinidisc_f::start_mask(lexer *p, fdm *a, ghostcell *pgc, field &f, field &L, const unsigned char *m)
{
    BASELOOP
    L.V[IJK] = 0.0;

    row_begin(p);

    ILOOP
    JLOOP
    column(p,f,0,p->knoz,[&](int kk){ const int q=cell_index(p,i,j,kk); return p->flag4[q]>OBJ_FLAG && m[q]; },[&](double Lv){ L.V[IJK] = Lv; });
}

void reinidisc_f::start_box(lexer *p, fdm *a, ghostcell *pgc, field &f, field &L, const int *b)
{
    row_begin(p);

    for(i=b[0]; i<b[1]; ++i)
    for(j=b[2]; j<b[3]; ++j)
    {
        for(k=b[4]; k<b[5]; ++k)
        L.V[IJK] = 0.0;

        column(p,f,b[4],b[5],[&](int kk){ return p->flag4[cell_index(p,i,j,kk)]>0; },[&](double Lv){ L.V[IJK] = Lv; });
    }
}

void reinidisc_f::stage(lexer *p, fdm *a, ghostcell *pgc, field &f0, field &fs, field &fo, field &dt, int s, const unsigned char *m)
{
    row_begin(p);

    ILOOP
    JLOOP
    {
        // the cells the mask leaves out: L 0, the same update
        if(m!=nullptr)
        KLOOP
        PBASECHECK
        if(!m[IJK])
        {
            if(s==0)
            fo.V[IJK] = f0.V[IJK] + dt.V[IJK]*0.0;

            if(s==1)
            fo.V[IJK] = 0.75*f0.V[IJK] + 0.25*fs.V[IJK] + 0.25*dt.V[IJK]*0.0;

            if(s==2)
            fo.V[IJK] = (1.0/3.0)*f0.V[IJK] + (2.0/3.0)*fs.V[IJK] + (2.0/3.0)*dt.V[IJK]*0.0;
        }

        auto want = [&](int kk){ const int q=cell_index(p,i,j,kk); return p->flag4[q]>OBJ_FLAG && (m==nullptr || m[q]); };

        if(s==0)
        column(p,fs,0,p->knoz,want,[&](double Lv){ fo.V[IJK] = f0.V[IJK] + dt.V[IJK]*Lv; });

        if(s==1)
        column(p,fs,0,p->knoz,want,[&](double Lv){ fo.V[IJK] = 0.75*f0.V[IJK] + 0.25*fs.V[IJK] + 0.25*dt.V[IJK]*Lv; });

        if(s==2)
        column(p,fs,0,p->knoz,want,[&](double Lv){ fo.V[IJK] = (1.0/3.0)*f0.V[IJK] + (2.0/3.0)*fs.V[IJK] + (2.0/3.0)*dt.V[IJK]*Lv; });
    }
}

namespace
{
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
    g = weno5_nug(qf,cf,isf,0,
            (F[-2*st]-F[-3*st])/D[-3], (F[-st]-F[-2*st])/D[-2], dm, dp, (F[2*st]-F[st])/D[1],
            psi,epsilon,wtype,teno_ct);

    if(xplus*lsSig<0.0 && xmin*lsSig<-xplus*lsSig)
    g = weno5_nug(qf,cf,isf,3,
            (F[-st]-F[-2*st])/D[-2], dm, dp, (F[2*st]-F[st])/D[1], (F[3*st]-F[2*st])/D[2],
            psi,epsilon,wtype,teno_ct);

    if(xplus*lsSig>0.0 && xmin*lsSig<0.0)
    g = 0.0;

    return g;
}
}

// F 99: a cell next to the surface is drawn to the value that has, to the neighbours across the surface, the
// ratio of the start of the reinitialisation: the crossings between them stay where they are (HCR-2, Hartmann,
// Meinke & Schroeder 2010, eq. 11; their factor 0.5). F: the level set at the cell i,j,k, H: that of the start
double reinidisc_f::hold_term(lexer *p, const double *F, const double *H) const
{
    const long sI = (long)p->jmax*p->kmax, sJ = p->kmax;
    const long st[6] = {-sI,sI,-1,1,-sJ,sJ};
    const int ns = (p->j_dir==1) ? 6 : 4;
    double target = 0.0;
    int m = 0;

    if(F[0]*H[0]>0.0)
    for(int q=0; q<ns; ++q)
    if(H[0]*H[st[q]]<0.0 && F[st[q]]*H[st[q]]>0.0)
    {
        target += F[st[q]]*H[0]/H[st[q]];
        ++m;
    }

    if(m==0)
    return 0.0;

    return 0.5*(target/double(m) - F[0])/(p->j_dir==0 ? MIN(p->DXP[IP],p->DZP[KP]) : MIN3(p->DXP[IP],p->DYP[JP],p->DZP[KP]));
}

// L of the cell i,j,k; 0 where fixed_interface keeps the cell.
// The values are bitwise those of the former disc with ddweno_nug::ddwenox/y/z; the cell is worked out
// on local variables (dir5 above, weno5_nug of weno_nug_func.h).
// (i, j, k: the arguments, not the indices of increment)
inline __attribute__((always_inline)) double reinidisc_f::lval_at(lexer *p, const double *F, int i, int j, int k) const
{
    const long sI = (long)p->jmax*p->kmax, sJ = p->kmax;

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

    double L = -(sign*dnorm - sign);

    if(held!=nullptr)
    L += hold_term(p,F,held + (IJK));

    return L;
}

double reinidisc_f::lval(lexer *p, fdm *a, field &f)
{
    return lval_at(p,f.V + (IJK),i,j,k);
}

void reinidisc_f::start_list(lexer *p, const field &f, const std::vector<int> &cell, std::vector<double> &L) const
{
    const int sj = p->kmax, si = p->jmax*p->kmax;
    L.resize(cell.size());

    // (a cell is some 30 ns of work: in threads from a few thousand cells on)
    const long n = long(cell.size()), grain = 512;
    auto part = [&](int q0, int q1)
    {
        for(long m=q0*grain; m<MIN(n,q1*grain); ++m)
        {
            const int q = cell[size_t(m)];
            L[size_t(m)] = lval_at(p,f.V+q,q/si+p->imin,(q/sj)%p->jmax+p->jmin,q%sj+p->kmin);
        }
    };

    if(host_par_on() && n>=2048)
    host_par(int((n+grain-1)/grain),part);
    else
    part(0,int((n+grain-1)/grain));
}

// ---------------------------------------------------------------------------------------------
// L of a row of cells i,j,k0..k1-1 into rL, bitwise that of lval: the same operations, cell by cell in
// the lanes of the vector unit.  Of a direction first the two one-sided differences and the side; the
// WENO derivative only when a cell of the row takes one, once with the stencil and the coefficients of its side
// (the signs of the reconstruction in the coefficients).
// ---------------------------------------------------------------------------------------------
namespace
{
// The roots of a row, four at a time.  Eigen's root of eight values (AVX-512) is an approximation, off in the
// last digit, and the cells before the first aligned address get the exact one: the result would depend on where
// the row lies in the memory, and two runs of one program would differ.  The root of four is exact everywhere.
inline void row_sqrt(double *const x, const int n)
{
    typedef Eigen::Map<Eigen::Array4d> four;
    int q = 0;

    for(; q+4<=n; q+=4)
    four(x+q) = four(x+q).sqrt();

    for(; q<n; ++q)
    x[q] = sqrt(x[q]);
}

enum rowcoef {RC_C1,RC_C2,RC_C3,RC_S10,RC_S11,RC_S12,RC_S20,RC_S21,RC_S22,RC_S30,RC_S31,RC_S32,
              RC_Q10,RC_Q11,RC_Q20,RC_Q21,RC_Q30,RC_Q31,RC_N};

// one of two values, both worked out: no branch in the loops over a row
inline __attribute__((always_inline)) double sel(const bool c, const double a, const double b) { return c ? a : b; }

// the coefficients of weno5_nug for the side up (0, 3), the reconstruction as sums
inline void row_coef(double *const *const qf, const double *const cf, double *const *const isf, const int up, double *const c, const int st)
{
    for(int m=0; m<3; ++m)
    {
        c[(RC_C1+m)*st] = cf[up+m];

        for(int n=0; n<3; ++n)
        c[(RC_S10+3*m+n)*st] = isf[up+m][n];

        c[(RC_Q10+2*m)*st] = qf[up+m][0];
    }

    c[RC_Q11*st] = (up==0) ? -qf[0][1] : qf[3][1];
    c[RC_Q21*st] = -qf[up+1][1];
    c[RC_Q31*st] = (up==0) ? qf[2][1] : -qf[5][1];
}

// the derivative of one direction; F: the field at the first cell, st: the stride of the direction.
// D(m,n): the spacing DXP/DYP/DZP m cells further of the cell n; C(q,n), E(q,n): the coefficients of the two sides.
// w: work rows of n values
template<class DD, class CC, class EE>
inline __attribute__((always_inline)) void row_dir(const int n, const double *__restrict const F, const long st, const DD &D, const CC &C, const EE &E,
                    const double *__restrict const sg, const double tie, const double psi, const double epsilon,
                    double *__restrict const g, double *__restrict const dm, double *__restrict const dp, double *__restrict const side)
{
    double any = 0.0;

    #pragma omp simd reduction(+:any)
    for(int q=0; q<n; ++q)
    {
        const double a = (F[q]-F[q-st])/D(-1,q);
        const double b = (F[q+st]-F[q])/D(0,q);
        const double xmin  = sel(fabs(a)<tie,0.0,a)*sg[q];
        const double xplus = sel(fabs(b)<tie,0.0,b)*sg[q];

        const double s1 = xmin>0.0 ? 1.0 : 0.0;
        const double s2 = xplus>-xmin ? 1.0 : 0.0;
        const double s3 = xplus<0.0 ? 1.0 : 0.0;
        const double s4 = xmin<-xplus ? 1.0 : 0.0;

        dm[q] = a;
        dp[q] = b;
        // 1: the stencil of the minus side, -1: of the plus side, 0: no slope
        side[q] = s1*s2 - s3*s4;
        any += fabs(side[q]);
    }

    if(any==0.0)
    {
        for(int q=0; q<n; ++q)
        g[q] = 0.0;

        return;
    }

    #pragma omp simd
    for(int q=0; q<n; ++q)
    {
        const bool u = side[q]<0.0;

        const double d1 = (F[q-st]-F[q-2*st])/D(-2,q);
        const double d4 = (F[q+2*st]-F[q+st])/D(1,q);
        const double np = F[q+3*st]-F[q+2*st], nm = F[q-2*st]-F[q-3*st];
        const double Dp = D(2,q), Dm = D(-3,q);
        const double d5 = sel(u,np,nm)/sel(u,Dp,Dm);
        const double d2 = dm[q], d3 = dp[q];

        const double q1 = sel(u,d1,d5);
        const double q2 = sel(u,d2,d1);
        const double q3 = sel(u,d3,d2);
        const double q4 = sel(u,d4,d3);
        const double q5 = sel(u,d5,d4);

        const double dq12 = q1 - q2;
        const double dq23 = q2 - q3;
        const double dq32 = q3 - q2;
        const double dq34 = q3 - q4;
        const double dq43 = q4 - q3;
        const double dq54 = q5 - q4;

        #define RCO(m) sel(u,E(m,q),C(m,q))
        const double is1 = RCO(RC_S10)*dq54*dq54 + RCO(RC_S11)*(dq54)*(dq34) + RCO(RC_S12)*dq34*dq34;
        const double is2 = RCO(RC_S20)*dq23*dq23 + RCO(RC_S21)*(dq43)*(dq23) + RCO(RC_S22)*dq43*dq43;
        const double is3 = RCO(RC_S30)*dq12*dq12 + RCO(RC_S31)*(dq32)*(dq12) + RCO(RC_S32)*dq32*dq32;

        const double c1 = RCO(RC_C1), c2 = RCO(RC_C2), c3 = RCO(RC_C3);

        const double is1_psi = is1 + psi;
        const double is2_psi = is2 + psi;
        const double is3_psi = is3 + psi;
        const double a1 = is1_psi*is1_psi;
        const double a2 = is2_psi*is2_psi;
        const double a3 = is3_psi*is3_psi;
        const double sum = c1/a1 + c2/a2 + c3/a3;
        const double w1 = c1/(epsilon + a1*sum);
        const double w2 = c2/(epsilon + a2*sum);
        const double w3 = c3/(epsilon + a3*sum);

        // (the differences of the two sides: q4-q3 for the minus side is q2-q3 for the plus side in the second
        // stencil, q1-q2 and q3-q2 change places in the third)
        const double r2a = sel(u,dq23,dq43);
        const double r2b = sel(u,dq43,dq23);
        const double r3a = sel(u,dq32,dq12);
        const double r3b = sel(u,dq12,dq32);

        const double v = w1*(q4 + RCO(RC_Q10)*(dq34) + RCO(RC_Q11)*(dq54))
                       + w2*(q3 + RCO(RC_Q20)*r2a + RCO(RC_Q21)*r2b)
                       + w3*(q2 + RCO(RC_Q30)*r3a + RCO(RC_Q31)*r3b);
        #undef RCO

        g[q] = sel(side[q]==0.0,0.0,v);
    }
}
}

// the work rows and the coefficients of the k-direction as rows
void reinidisc_f::row_begin(lexer *p)
{
    const int n = p->knoz;

    if((int)rL.size()<n)
    {
        rL.resize(n);
        rwork.resize(size_t(8)*n);
    }

    rcz.resize(size_t(2*RC_N)*n);

    if(wtype==0)
    for(int kk=0; kk<n; ++kk)
    {
        row_coef(qfz[kk+marge][0],cfz[kk+marge][0],isfz[kk+marge][0],0,&rcz[kk],n);
        row_coef(qfz[kk+marge][0],cfz[kk+marge][0],isfz[kk+marge][0],3,&rcz[size_t(RC_N)*n+kk],n);
    }
}

// The row and the cells next to it hold one value (the distance to a body further away than it is cut off,
// 10 cells: most of a tank): no slope in any direction, L is the sign of the value
bool reinidisc_f::flat_row(lexer *p, const double *F, int n)
{
    const double c = F[0];

    if(!(fabs(c)>1.0e-100 && fabs(c)<1.0e100))
    return false;

    // (2D: the cells beside the plane count for the sign of fixed_interface alone)
    const long sI = (long)p->jmax*p->kmax, sJ = (p->j_dir==1 || fixed_interface) ? p->kmax : 0;

    if(F[n-1]!=c || F[-1]!=c || F[n]!=c || F[sI]!=c || F[-sI]!=c || F[sJ]!=c || F[-sJ]!=c)
    return false;

    double other = 0.0;

    #pragma omp simd reduction(+:other)
    for(int q=0; q<n; ++q)
    other += fabs(F[q]-c) + fabs(F[q+sI]-c) + fabs(F[q-sI]-c) + fabs(F[q+sJ]-c) + fabs(F[q-sJ]-c);

    if(!(other==0.0))
    return false;

    // (fixed_interface with one sign all around: the cell takes part)
    const double L = c>0.0 ? 1.0 : -1.0;

    for(int q=0; q<n; ++q)
    rL[q] = L;

    return true;
}

void reinidisc_f::lrow(lexer *p, field &f, int k0, int k1)
{
    const int n = k1-k0;

    k = k0;

    if(flat_row(p,f.V + (IJK),n))
    return;

    // F 37: the other weights cell by cell
    if(wtype!=0)
    {
        for(k=k0; k<k1; ++k)
        rL[k-k0] = lval(p,nullptr,f);

        return;
    }

    const long sI = (long)p->jmax*p->kmax, sJ = p->kmax;
    const double *__restrict const F = f.V + (IJK);
    const int nz = p->knoz;

    double *__restrict const L  = rL.data();
    double *__restrict const sg = rwork.data();
    double *__restrict const gx = sg + nz;
    double *__restrict const gy = gx + nz;
    double *__restrict const gz = gy + nz;
    double *__restrict const w1 = gz + nz;
    double *__restrict const w2 = w1 + nz;
    double *__restrict const w3 = w2 + nz;
    double *__restrict const dn = w3 + nz;

    #pragma omp simd
    for(int q=0; q<n; ++q)
    sg[q] = (fabs(F[q])<1.0e-8) ? 1.0 : (F[q]<0.0 ? -1.0 : 1.0);

    double c[RC_N], e[RC_N];

    auto CC = [&](int m, int) { return c[m]; };
    auto EE = [&](int m, int) { return e[m]; };

    row_coef(qfx[IP][0],cfx[IP][0],isfx[IP][0],0,c,1);
    row_coef(qfx[IP][0],cfx[IP][0],isfx[IP][0],3,e,1);
    {
        const double *const D = p->DXP+IP;
        const double d[6] = {D[-3],D[-2],D[-1],D[0],D[1],D[2]};
        row_dir(n,F,sI,[&](int m, int) { return d[m+3]; },CC,EE,sg,tie,psi,epsilon,gx,w1,w2,w3);
    }

    if(p->j_dir==1)
    {
        row_coef(qfy[JP][0],cfy[JP][0],isfy[JP][0],0,c,1);
        row_coef(qfy[JP][0],cfy[JP][0],isfy[JP][0],3,e,1);
        const double *const D = p->DYP+JP;
        const double d[6] = {D[-3],D[-2],D[-1],D[0],D[1],D[2]};
        row_dir(n,F,sJ,[&](int m, int) { return d[m+3]; },CC,EE,sg,tie,psi,epsilon,gy,w1,w2,w3);
    }

    else
    for(int q=0; q<n; ++q)
    gy[q] = 0.0;

    {
        const double *__restrict const D = p->DZP+KP;
        const double *__restrict const cz = &rcz[k0], *__restrict const ez = &rcz[size_t(RC_N)*nz+k0];
        row_dir(n,F,1,[=](int m, int q) { return D[q+m]; },[=](int m, int q) { return cz[m*nz+q]; },[=](int m, int q) { return ez[m*nz+q]; },
                sg,tie,psi,epsilon,gz,w1,w2,w3);
    }

    #pragma omp simd
    for(int q=0; q<n; ++q)
    dn[q] = gx[q]*gx[q] + gy[q]*gy[q] + gz[q]*gz[q];

    row_sqrt(dn,n);

    const double *__restrict const DZN = p->DZN+KP;
    const double DX = p->DXN[IP], DY = p->DYN[JP];
    const bool d2 = p->j_dir==0;

    #pragma omp simd
    for(int q=0; q<n; ++q)
    {
        const double deltax = d2 ? (1.0/2.0)*(DX + DZN[q]) : (1.0/3.0)*(DX + DY + DZN[q]);
        w1[q] = F[q]*F[q] + dn[q]*dn[q]*deltax*deltax;
    }

    row_sqrt(w1,n);

    #pragma omp simd
    for(int q=0; q<n; ++q)
    {
        double sign = F[q]/w1[q];
        sign = sign!=sign ? 1.0 : sign;
        L[q] = -(sign*dn[q] - sign);
    }

    // the cells next to the surface keep their value
    if(fixed_interface)
    #pragma omp simd
    for(int q=0; q<n; ++q)
    {
        const double pos = (F[q]>=0.0 ? 1.0 : 0.0) + (F[q+sI]>=0.0 ? 1.0 : 0.0) + (F[q-sI]>=0.0 ? 1.0 : 0.0) + (F[q+sJ]>=0.0 ? 1.0 : 0.0)
                         + (F[q-sJ]>=0.0 ? 1.0 : 0.0) + (F[q+1]>=0.0 ? 1.0 : 0.0) + (F[q-1]>=0.0 ? 1.0 : 0.0);
        const double neg = (F[q]<0.0 ? 1.0 : 0.0) + (F[q+sI]<0.0 ? 1.0 : 0.0) + (F[q-sI]<0.0 ? 1.0 : 0.0) + (F[q+sJ]<0.0 ? 1.0 : 0.0)
                         + (F[q-sJ]<0.0 ? 1.0 : 0.0) + (F[q+1]<0.0 ? 1.0 : 0.0) + (F[q-1]<0.0 ? 1.0 : 0.0);
        L[q] = sel(MAX(pos,neg)==7.0,L[q],0.0);
    }

    // F 99, as lval
    if(held!=nullptr)
    for(k=k0; k<k1; ++k)
    L[k-k0] += hold_term(p,F + (k-k0),held + (IJK));
}
