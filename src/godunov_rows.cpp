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

#include"air_skip.h"
#include"godunov.h"
#include"godunov_row.h"
#include"lexer.h"
#include"fdm.h"
#include"field.h"
#include<cmath>
#include<algorithm>

// The convection of godunov::start by rows along z.  The slopes and the transverse terms of two slices in x only (they were
// kept for the whole grid: 11 to 18 arrays of its size, written and read again for every component), every face once, and the
// operations of a control volume in the lanes of the vector unit, in the same order: the values are those of godunov::start,
// to the last bit.  Without the mass flux (N 59 0, the level set) or with N 59 2 and the level set before its transport (the
// one-step scheme as it is set by default); the other forms (N 59 1, 3, N 65) stay with godunov::start

namespace
{
inline __attribute__((always_inline)) double mn(const double x, const double y) { return y<x ? y : x; }
inline __attribute__((always_inline)) double mx(const double x, const double y) { return x<y ? y : x; }

// what the face states take from a row of control volumes
struct gslice
{
    const double *f;                        // the variable
    const double *c[3], *s[3], *t[3];       // velocity, slope and transverse term of the three directions
};

// The states on the faces between the control volumes A (upwind for a positive velocity) and B, godunov::start state().
// un: the velocity on the face; wa, wb: the widths; d: the direction, e1, e2: the two others in the order of the sum
template<class WA, class WB>
inline __attribute__((always_inline)) void state_row(const int n, const double hdt, const gslice &A, const gslice &B, const int oa, const int ob,
                       const int d, const int e1, const int e2, const WA &wa, const WB &wb,
                       const double *__restrict const un, double *__restrict const u)
{
    const double *__restrict const fa_ = A.f+oa, *__restrict const ca = A.c[d]+oa, *__restrict const sa = A.s[d]+oa;
    const double *__restrict const ta1 = A.t[e1]+oa, *__restrict const ta2 = A.t[e2]+oa;
    const double *__restrict const fb_ = B.f+ob, *__restrict const cb = B.c[d]+ob, *__restrict const sb = B.s[d]+ob;
    const double *__restrict const tb1 = B.t[e1]+ob, *__restrict const tb2 = B.t[e2]+ob;

    #pragma omp simd
    for(int k=0; k<n; ++k)
    {
        const double fa = fa_[k] + (0.5*wa(k) - hdt*ca[k])*sa[k] - hdt*(ta1[k]+ta2[k]);
        const double fb = fb_[k] - (0.5*wb(k) + hdt*cb[k])*sb[k] - hdt*(tb1[k]+tb2[k]);
        u[k] = sel(un[k]>0.0, fa, sel(un[k]<0.0, fb, 0.5*(fa+fb)));
    }
}
}

bool godunov::start_rows(lexer *p, fdm *a, field &f, int ipol, field &U, field &V, field &W)
{
    const bool cons = (ipol<=3 && p->N59>0 && p->F30>0);

    if(cons && (p->N59!=2 || cphi==nullptr))
    return false;

    if(ipol<=3 && p->N65>0 && p->N57>0.0 && p->F30>0)
    return false;

    const unsigned char *const skip = (ipol<=3 && p->N59==0) ? air_skip : nullptr;

    const bool ydir = (p->j_dir==1);
    const double hdt = 0.5*p->dt;
    const int s = ipol-1;                                       // the direction of the staggering (3: none)
    const int es[3] = {s==0, s==1, s==2};
    const long S[3] = {(long)p->jmax*p->kmax, p->kmax, 1};
    const long q0 = -p->imin*S[0] - p->jmin*S[1] - p->kmin;     // the cell (0,0,0)
    const long ss = s<3 ? S[s] : 0;

    const int nic = p->knox - (s==0 ? p->ulast : 0);
    const int njc = p->knoy - (s==1 ? p->vlast : 0);
    const int nkc = p->knoz - (s==2 ? p->wlast : 0);
    const int nk = p->knoz+2;                                   // the rows of a slice: k = -1 .. knoz
    const int j0r = ydir ? -1 : 0;
    const int njr = ydir ? p->knoy+2 : 1;

    const int *const flag = ipol==1 ? p->flag1 : (ipol==2 ? p->flag2 : (ipol==3 ? p->flag3 : p->flag4));
    double *const out = ipol==1 ? a->F.V : (ipol==2 ? a->G.V : (ipol==3 ? a->H.V : a->L.V));
    const double *const UV[3] = {U.V, V.V, W.V};

    long o[3][4];
    for(int d=0; d<3; ++d)
    godunov_offsets(ipol,d,S,o[d]);
    const bool mean = (ipol<=3);

    // the work rows
    const size_t slice = size_t(9)*njr*nk;
    const size_t xface = size_t(2)*njr*nk;
    win.assign(2*slice + 2*xface + size_t(40)*nk, 0.0);
    double *const sl0 = win.data();
    double *const xf0 = sl0 + 2*slice;
    double *w0 = xf0 + 2*xface;
    auto row = [&]() { double *r = w0; w0 += nk; return r; };

    double *const dzl = row(), *const dzr = row(), *const wz = row(), *const zero = row();
    double *const band = row(), *const xx = row();
    double *yu[2] = {row(),row()}, *yh[2] = {row(),row()};
    double *const zu = row(), *const zh = row(), *const un = row();
    double *const vx1 = row(), *const vx2 = row(), *const vy1 = row(), *const vy2 = row(), *const vz1 = row(), *const vz2 = row();
    double *const r0 = row(), *const rl = row(), *const val = row(), *const rnw = row(), *const unw = row(), *const bad = row();

    for(int m=0; m<nk; ++m)
    {
    dzl[m] = pos(p,ipol,2,m-1)-pos(p,ipol,2,m-2);
    dzr[m] = pos(p,ipol,2,m)-pos(p,ipol,2,m-1);
    wz[m] = width(p,ipol,2,m-1);
    }

    const bool far = (ipol<=3 && p->N56>0.0 && p->F30>0);

    // the slopes and transverse terms of the slice ii into the window n
    auto make = [&](int n, int ii)
    {
        const double xl = pos(p,ipol,0,ii)-pos(p,ipol,0,ii-1), xr = pos(p,ipol,0,ii+1)-pos(p,ipol,0,ii);

        for(int jr=0; jr<njr; ++jr)
        {
            const int jj = jr+j0r;
            const long c = q0 + ii*S[0] + jj*S[1] - 1;
            double *const w = sl0 + n*slice + size_t(9)*jr*nk;
            const double *const F = f.V+c;

            godunov_row(nk,F,S[0],[=](int){return xl;},[=](int){return xr;},U.V+c,o[0],mean,w,w+3*nk,w+6*nk);

            if(ydir)
            {
            const double yl = pos(p,ipol,1,jj)-pos(p,ipol,1,jj-1), yr = pos(p,ipol,1,jj+1)-pos(p,ipol,1,jj);
            godunov_row(nk,F,S[1],[=](int){return yl;},[=](int){return yr;},V.V+c,o[1],mean,w+nk,w+4*nk,w+7*nk);
            }

            godunov_row(nk,F,1,[=](int k){return dzl[k];},[=](int k){return dzr[k];},W.V+c,o[2],mean,w+2*nk,w+5*nk,w+8*nk);

            // N 56, as godunov::start
            if(far)
            {
                const double *const ph = a->phi.V+c, *const pn = ph+ss;
                const double hx = width(p,ipol,0,ii), hy = ydir ? width(p,ipol,1,jj) : 0.0, n56 = p->N56;
                double *__restrict const s1 = w+3*nk, *__restrict const s2 = w+4*nk, *__restrict const s3 = w+5*nk;

                #pragma omp simd
                for(int k=0; k<nk; ++k)
                {
                    double h = mn(hx,wz[k]);
                    h = ydir ? mn(h,hy) : h;
                    const bool z = 0.5*(ph[k]+pn[k]) < -n56*h;
                    s1[k] = z ? 0.0 : s1[k];
                    s2[k] = z ? 0.0 : s2[k];
                    s3[k] = z ? 0.0 : s3[k];
                }
            }
        }
    };

    auto take = [&](int n, int ii, int jj) -> gslice
    {
        const double *const w = sl0 + n*slice + size_t(9)*(jj-j0r)*nk;
        gslice g;
        g.f = f.V + q0 + ii*S[0] + jj*S[1] - 1;
        for(int d=0; d<3; ++d)
        {
        g.c[d] = w+d*nk;
        g.s[d] = w+(3+d)*nk;
        g.t[d] = w+(6+d)*nk;
        }
        return g;
    };

    // the velocities on the lower (b 0) or upper (b 1) faces of a row in direction d
    auto vface = [&](int d, int b, int ii, int jj, double *__restrict v)
    {
        const double *const w = UV[d] + q0 + ii*S[0] + jj*S[1] - 1;
        const double *__restrict const x = w+o[d][2*b], *__restrict const y = w+o[d][2*b+1];

        if(mean)
        #pragma omp simd
        for(int k=0; k<nk; ++k)
        v[k] = 0.5*(x[k]+y[k]);

        else
        std::copy(x,x+nk,v);
    };

    // N 59: the widths of the interface in the cells of the two level sets
    field &ph0 = (cphi!=nullptr) ? *cphi : a->phi;
    if(cons)
    {
        if(!held || !widths[0].holds(p,a->phi))
        widths[0].reset(p,a->phi);
        if(!held || !widths[1].holds(p,ph0))
        widths[1].reset(p,ph0);
    }

    // the density of the control volumes of a row from the level set ph, its widths ws: rho_cv
    auto rho_row = [&](field &ph, interface_width_store &ws, int ii, int jj, double *r)
    {
        const double *__restrict const x1 = ph.V + q0 + ii*S[0] + jj*S[1] - 1, *__restrict const x2 = x1+ss;

        #pragma omp simd
        for(int k=0; k<nk; ++k)
        xx[k] = 0.5*(x1[k]+x2[k]);

        density_band(p,ii,jj,-1,nk,es[0],es[1],es[2],band);
        density_row(nk,xx,band,p->W1,p->W3,r,[&](int k){ return 0.5*(ws.at(p,ph,ii,jj,k-1) + ws.at(p,ph,ii+es[0],jj+es[1],k-1+es[2])); });
    };

    // the density on the upper faces in direction d of a row, from the level set at the half step: hface
    auto hrow = [&](int d, int ii, int jj, int n, double *r)
    {
        const double *const x0 = a->phi.V + q0 + ii*S[0] + jj*S[1] - 1;
        const double *const y0 = cphi->V + q0 + ii*S[0] + jj*S[1] - 1;
        const bool mid = cmid;

        if(d==s)
        {
            const double *__restrict const x1 = x0+ss, *__restrict const y1 = y0+ss;

            #pragma omp simd
            for(int k=0; k<n; ++k)
            xx[k] = mid ? x1[k] : 0.5*(y1[k]+x1[k]);

            density_band(p,ii+es[0],jj+es[1],-1+es[2],n,0,0,0,band);
            density_row(n,xx,band,p->W1,p->W3,r,[&](int k)
            {
                const double w = widths[0].at(p,a->phi,ii+es[0],jj+es[1],k-1+es[2]);
                return 0.5*(w+w);
            });
        }
        else
        {
            const long sd = S[d];

            #pragma omp simd
            for(int k=0; k<n; ++k)
            {
                const double a1 = mid ? x0[k]       : 0.5*(y0[k]       + x0[k]);
                const double a2 = mid ? x0[k+ss]    : 0.5*(y0[k+ss]    + x0[k+ss]);
                const double a3 = mid ? x0[k+sd]    : 0.5*(y0[k+sd]    + x0[k+sd]);
                const double a4 = mid ? x0[k+ss+sd] : 0.5*(y0[k+ss+sd] + x0[k+ss+sd]);
                xx[k] = 0.25*(a1 + a2 + a3 + a4);
            }

            density_band(p,ii,jj,-1,n,es[0],es[1],es[2],band);
            density_row(n,xx,band,p->W1,p->W3,r,[&](int k){ return 0.5*(widths[0].at(p,a->phi,ii,jj,k-1) + widths[0].at(p,a->phi,ii+es[0],jj+es[1],k-1+es[2])); });
        }
    };

    // the states (and densities) on the faces between the slices ii and ii+1, in the windows n and 1-n
    auto xfaces = [&](int nf, int n, int ii)
    {
        const double wa = width(p,ipol,0,ii), wb = width(p,ipol,0,ii+1);

        for(int jj=0; jj<njc; ++jj)
        {
            double *const u = xf0 + nf*xface + size_t(2)*jj*nk;
            vface(0,1,ii,jj,un);
            state_row(nk,hdt,take(n,ii,jj),take(1-n,ii+1,jj),0,0,0,1,2,[=](int){return wa;},[=](int){return wb;},un,u);
            if(cons)
            hrow(0,ii,jj,nk,u+nk);
        }
    };

    auto yfaces = [&](int nr, int n, int ii, int jj)
    {
        const double wa = width(p,ipol,1,jj), wb = width(p,ipol,1,jj+1);
        vface(1,1,ii,jj,un);
        state_row(nk,hdt,take(n,ii,jj),take(n,ii,jj+1),0,0,1,0,2,[=](int){return wa;},[=](int){return wb;},un,yu[nr]);
        if(cons)
        hrow(1,ii,jj,nk,yh[nr]);
    };

    const double dtu = (cdt>0.0) ? cdt : p->dt;
    const double rmin = 0.5*std::min(p->W1,p->W3);

    int n = 0, nf = 0;
    make(0,-1);
    make(1,0);
    xfaces(0,0,-1);
    n = 1;

    for(int ii=0; ii<nic; ++ii)
    {
        // the window n: the slice ii, 1-n: the slice ii+1; the faces nf: below ii, 1-nf: above
        make(1-n,ii+1);
        xfaces(1-nf,n,ii);

        const double wx = width(p,ipol,0,ii);
        int nr = 0;
        if(ydir)
        yfaces(0,n,ii,-1);

        for(int jj=0; jj<njc; ++jj)
        {
            const double *__restrict const xu1 = xf0 + nf*xface + size_t(2)*jj*nk, *__restrict const xh1 = xu1+nk;
            const double *__restrict const xu2 = xf0 + (1-nf)*xface + size_t(2)*jj*nk, *__restrict const xh2 = xu2+nk;
            const double wy = ydir ? width(p,ipol,1,jj) : 1.0;
            const long c = q0 + ii*S[0] + jj*S[1] - 1;

            if(ydir)
            yfaces(1-nr,n,ii,jj);
            const double *__restrict const yu1 = ydir ? yu[nr] : zero, *__restrict const yh1 = ydir ? yh[nr] : zero;
            const double *__restrict const yu2 = ydir ? yu[1-nr] : zero, *__restrict const yh2 = ydir ? yh[1-nr] : zero;
            nr = 1-nr;

            vface(0,0,ii,jj,vx1);
            vface(0,1,ii,jj,vx2);
            if(ydir)
            {
            vface(1,0,ii,jj,vy1);
            vface(1,1,ii,jj,vy2);
            }
            vface(2,0,ii,jj,vz1);
            vface(2,1,ii,jj,vz2);

            // zu[m]: the face above the control volume m
            const gslice g = take(n,ii,jj);
            state_row(nk-1,hdt,g,g,0,1,2,0,1,[=](int k){return wz[k];},[=](int k){return wz[k+1];},vz2,zu);

            const int *__restrict const fl = flag+c;
            const double *__restrict const F = g.f;
            double *__restrict const L = out+c;
            const unsigned char *const sk = skip!=nullptr ? skip+c : nullptr;

            if(!cons)
            {
                #pragma omp simd
                for(int m=1; m<=nkc; ++m)
                {
                    double v = 0.0;
                    v -= 0.5*(vx1[m]+vx2[m])*(xu2[m]-xu1[m])/wx;
                    const double vy = v - 0.5*(vy1[m]+vy2[m])*(yu2[m]-yu1[m])/wy;
                    v = ydir ? vy : v;
                    v -= 0.5*(vz1[m]+vz2[m])*(zu[m]-zu[m-1])/wz[m];
                    val[m] = v;
                }

                if(sk!=nullptr)
                {
                for(int m=1; m<=nkc; ++m)
                if(fl[m]>0 && !sk[m])
                L[m] += val[m];
                }
                else
                #pragma omp simd
                for(int m=1; m<=nkc; ++m)
                {
                const double v = L[m]+val[m];
                L[m] = fl[m]>0 ? v : L[m];
                }

                continue;
            }

            hrow(2,ii,jj,nk-1,zh);
            rho_row(ph0,widths[1],ii,jj,r0);
            if(lost!=nullptr)
            rho_row(a->phi,widths[0],ii,jj,rl);

            double nbad = 0.0;

            // u* = (rho u - dt div(m u))/(rho - dt div(m)), as term_cons of godunov::start
            #pragma omp simd reduction(+:nbad)
            for(int m=1; m<=nkc; ++m)
            {
                double Dm = 0.0, Du = 0.0, Dv = 0.0, umin = F[m], umax = F[m];

                {
                const double m2 = vx2[m]*xh2[m], m1 = vx1[m]*xh1[m], u1 = xu1[m], u2 = xu2[m];
                Dm += (m2-m1)/wx;
                umin = mn(umin,mn(u1,u2));
                umax = mx(umax,mx(u1,u2));
                Du += (m2*u2 - m1*u1)/wx;
                Dv += (vx2[m]-vx1[m])/wx;
                }

                {
                const double m2 = vy2[m]*yh2[m], m1 = vy1[m]*yh1[m], u1 = yu1[m], u2 = yu2[m];
                const double dm = Dm + (m2-m1)/wy;
                const double lo = mn(umin,mn(u1,u2)), hi = mx(umax,mx(u1,u2));
                const double du = Du + (m2*u2 - m1*u1)/wy;
                const double dv = Dv + (vy2[m]-vy1[m])/wy;
                Dm = ydir ? dm : Dm;
                Du = ydir ? du : Du;
                Dv = ydir ? dv : Dv;
                umin = ydir ? lo : umin;
                umax = ydir ? hi : umax;
                }

                {
                const double m2 = vz2[m]*zh[m], m1 = vz1[m]*zh[m-1], u1 = zu[m-1], u2 = zu[m];
                Dm += (m2-m1)/wz[m];
                umin = mn(umin,mn(u1,u2));
                umax = mx(umax,mx(u1,u2));
                Du += (m2*u2 - m1*u1)/wz[m];
                Dv += (vz2[m]-vz1[m])/wz[m];
                }

                const double rf = r0[m], sf = F[m];
                const double rnew = rf - dtu*(Dm - rf*Dv);
                const double ust = (rf*sf - dtu*(Du - rf*sf*Dv))/rnew;

                const double ok = (rnew>=rmin ? 1.0 : 0.0)*(rnew>=0.5*rf ? 1.0 : 0.0)*(ust>=umin ? 1.0 : 0.0)*(ust<=umax ? 1.0 : 0.0);
                const double in = fl[m]>0 ? 1.0 : 0.0;
                bad[m] = in*(1.0-ok);
                nbad += bad[m];
                rnw[m] = rnew;
                unw[m] = ust;
                val[m] = (ust - sf)/dtu;
            }

            if(lost!=nullptr)
            {
                double *__restrict const lo = lost+c;

                #pragma omp simd
                for(int m=1; m<=nkc; ++m)
                {
                const double v = (rnw[m]-rl[m])*unw[m];
                lo[m] = (fl[m]>0 && bad[m]==0.0) ? v : lo[m];
                }
            }

            // the control volumes the second-order update is not taken for: first-order upwind states, where that fails
            // too the advective form (godunov::start)
            if(nbad>0.0)
            for(int m=1; m<=nkc; ++m)
            if(bad[m]!=0.0)
            {
                const int kk = m-1;
                const double rf = r0[m], sf = F[m];
                double Dv = 0.0, Dm1 = 0.0, Du1 = 0.0;

                Dv += (vx2[m]-vx1[m])/wx;
                if(ydir)
                Dv += (vy2[m]-vy1[m])/wy;
                Dv += (vz2[m]-vz1[m])/wz[m];

                auto flux = [&](int d, double v1, double v2, double w)
                {
                    const int di = d==0, dj = d==1, dk = d==2;
                    double r2, u2, r1, u1;
                    if(v2>=0.0)
                    {
                    r2 = rf;
                    u2 = sf;
                    }
                    else
                    {
                    r2 = rho_cv(p,ph0,ipol,ii+di,jj+dj,kk+dk);
                    u2 = F[m+S[d]];
                    }
                    if(v1>=0.0)
                    {
                    r1 = rho_cv(p,ph0,ipol,ii-di,jj-dj,kk-dk);
                    u1 = F[m-S[d]];
                    }
                    else
                    {
                    r1 = rf;
                    u1 = sf;
                    }
                    Dm1 += (v2*r2 - v1*r1)/w;
                    Du1 += (v2*r2*u2 - v1*r1*u1)/w;
                };

                flux(0,vx1[m],vx2[m],wx);
                if(ydir)
                flux(1,vy1[m],vy2[m],wy);
                flux(2,vz1[m],vz2[m],wz[m]);

                const double rnew1 = rf - dtu*(Dm1 - rf*Dv);

                if(rnew1 >= rmin)
                {
                const double ust = (rf*sf - dtu*(Du1 - rf*sf*Dv))/rnew1;
                if(lost!=nullptr)
                lost[c+m] = (rnew1 - rl[m])*ust;
                val[m] = (ust - sf)/dtu;
                }
                else
                {
                double v = 0.0;
                v -= 0.5*(vx1[m]+vx2[m])*(xu2[m]-xu1[m])/wx;
                if(ydir)
                v -= 0.5*(vy1[m]+vy2[m])*(yu2[m]-yu1[m])/wy;
                v -= 0.5*(vz1[m]+vz2[m])*(zu[m]-zu[m-1])/wz[m];
                val[m] = v;
                }
            }

            #pragma omp simd
            for(int m=1; m<=nkc; ++m)
            {
            const double v = L[m]+val[m];
            L[m] = fl[m]>0 ? v : L[m];
            }
        }

        n = 1-n;
        nf = 1-nf;
    }

    return true;
}
