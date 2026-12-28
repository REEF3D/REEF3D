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

#include"nhflow_reconstruct_weno.h"
#include"lexer.h"
#include"ghostcell.h"
#include"fdm_nhf.h"
#include"patchBC_interface.h"

namespace
{
// A 527 3, the limited value: van Leer slopes (harmonic mean) of the two cells of a face
struct lim_coef
{
    double rm,r0,rp;    // 1/distance of the cell centres: i-1,i / i,i+1 / i+1,i+2
    double hl,hr;       // half the cell size, left and right of the face
};

inline lim_coef lim_coef_load(const double *DP, const double *DN, int n)
{
    return {1.0/DP[n-1], 1.0/DP[n], 1.0/DP[n+1], 0.5*DN[n], 0.5*DN[n+1]};
}

inline double vanleer(double a, double b)
{
    return a*b>0.0 ? 2.0*a*b/(a+b) : 0.0;
}

// cells i-1 to i+2, face i+1/2
inline void lim_face(const lim_coef &l, double fm, double f0, double f1, double f2, double &fs, double &fn)
{
    const double s0 = (f1-f0)*l.r0;

    fs = f0 + l.hl*vanleer((f0-fm)*l.rm,s0);
    fn = f1 - l.hr*vanleer(s0,(f2-f1)*l.rp);
}
}

nhflow_reconstruct_weno::nhflow_reconstruct_weno(lexer* p, patchBC_interface *ppBC) : weno_nug_func(p), dfdx(p), dfdy(p), share(p), share_n(p)
{
    pBC = ppBC;
    // calloc (Darray_lazy): no memory while a run does not reconstruct with WENO (the semi-implicit step)
    p->Darray_lazy(DFDX,p->imax*p->jmax*(p->kmax+2));
    
    uf=vf=wf=0;
    
    // nonlinear weights for all reconstruction paths (A527: 0 WENO-JS, 1 WENO-Z, 2 TENO5, 3 TENO5, limited at fronts)
    // A 527 3: vertical reconstruction and semi-implicit step (no reconstruct_2D_x) with WENO-Z
    blend = (p->A527==3 && p->A510<10);
    set_weno_weights(p->A527==3 ? 1 : p->A527,p->A528);
}

nhflow_reconstruct_weno::~nhflow_reconstruct_weno()
{
    free(DFDX);
}

// ---------------------------------------------------------------------------
// A 527 3: share of the limited value (van Leer) in the blend
//      f = share*f_limited + (1-share)*f_TENO5
// TENO5 keeps the short waves of a coarse grid but overshoots at bores; WENO-JS and WENO-Z overshoot there
// too when the bore is lower than about the depth ahead (3 to 5 % of its height), the limited value does not.
// A front between two cells is steep (slope of the water level) or high (step over the depth, for cells much longer
// than the depth):
//                        slope        step/depth
//   hydrostatic          0.2 to 0.3   0.15 to 0.3    every jump is a bore, a captured one gets steeper with every finer grid
//   non-hydrostatic      0.5 to 0.7   0.4  to 0.8    dispersion carries steep waves up to a slope of 0.58 (30 deg, the
//                                                    highest wave); lower limits damp short waves before they break
// (the share is 0 at the first, 1 at the second value)
// next to dry cells the step is large: 1
// The maximum over 2 cells on each side, then a taper over 2 more
// ---------------------------------------------------------------------------
void nhflow_reconstruct_weno::front_share(lexer* p, ghostcell *pgc, fdm_nhf *d, slice &eta)
{
    const bool hyd = p->A520==0;
    const double slope0 = hyd ? 0.2 : 0.5, slope1 = hyd ? 0.3 : 0.7;
    const double step0 = hyd ? 0.15 : 0.4, step1 = hyd ? 0.3 : 0.8;
    const int cells = 2, taper = 2;

    auto step = [&](int di, int dj)
    {
        const double de = fabs(eta(i+di,j+dj)-eta(i,j));
        double ds = di>0 ? p->DXP[IP] : (di<0 ? p->DXP[IM1] : (dj>0 ? p->DYP[JP] : p->DYP[JM1]));

        if(p->geo_curv==1)
        {
        const int n = (i-p->imin)*p->jmax + (j-p->jmin), m = (i+di-p->imin)*p->jmax + (j+dj-p->jmin);
        ds = MAX(hypot(p->XC2D[m]-p->XC2D[n],p->YC2D[m]-p->YC2D[n]),1.0e-20);
        }

        const double h = 0.5*(MAX(eta(i,j)+d->depth(i,j),p->A544) + MAX(eta(i+di,j+dj)+d->depth(i+di,j+dj),p->A544));

        return MIN(MAX(MAX((de/ds - slope0)/(slope1-slope0),(de/h - step0)/(step1-step0)),0.0),1.0);
    };

    SLICELOOP4
    {
        share(i,j) = MAX(step(-1,0),step(1,0));

        if(p->j_dir==1)
        share(i,j) = MAX(share(i,j),MAX(step(0,-1),step(0,1)));
    }
    pgc->gcsl_start4(p,share,1);

    for(int n=0; n<cells+taper; ++n)
    {
        const double drop = n<cells ? 0.0 : 1.0/double(taper+1);

        SLICELOOP4
        {
        double s = MAX(share(i-1,j),share(i+1,j));

        if(p->j_dir==1)
        s = MAX(s,MAX(share(i,j-1),share(i,j+1)));

        share_n(i,j) = MAX(share(i,j),s-drop);
        }

        SLICELOOP4
        share(i,j) = share_n(i,j);

        pgc->gcsl_start4(p,share,1);
    }
}

// The WENO coefficients of weno_nug_func come in two sets: [0] for values in the cells between the grid lines XN (YN, ZN), the
// faces are the grid lines, and [1] for values in the cells of the staggered velocities, between the cell centres XP. All
// variables of NHFLOW are cell values: uf = vf = wf = 0. With the set 1 in x and y (before) the reconstruction on a stretched
// grid was that of a grid shifted by half a cell to one side: a wave symmetric about the middle of a symmetric basin lost its
// symmetry (1 - 6 % of its height within 3 s on cells of 0.54 and 1.27 m). On a uniform grid both sets are the same. As in
// the wetdry slopes below, where the distance from the centre to the face is half the width of the cell (before: half the
// distance of the centres to the west)
void nhflow_reconstruct_weno::reconstruct_2D_x(lexer* p, ghostcell *pgc, fdm_nhf *d, slice& f, slice &fs, slice &fn)
{
    uf=0;
    vf=0;
    wf=0;

    if(blend)
    front_share(p,pgc,d,f);
    
    SLICELOOP1
    {
    // left
	iqmin_sl(p,f);
	is_min_x();
	weight_min_x();

	fs(i,j) = w1x*(q4 + qfx[IP][uf][0][0]*(q3-q4) - qfx[IP][uf][0][1]*(q5-q4))
    
            + w2x*(q3 + qfx[IP][uf][1][0]*(q4-q3) - qfx[IP][uf][1][1]*(q2-q3))
          
            + w3x*(q2 + qfx[IP][uf][2][0]*(q1-q2) + qfx[IP][uf][2][1]*(q3-q2));
	
    // right
	iqmax_sl(p,f);
	is_max_x();
	weight_max_x();
    
	fn(i,j) = w1x*(q4 + qfx[IP][uf][3][0]*(q3-q4) + qfx[IP][uf][3][1]*(q5-q4))
    
            + w2x*(q3 + qfx[IP][uf][4][0]*(q2-q3) - qfx[IP][uf][4][1]*(q4-q3))
          
            + w3x*(q2 + qfx[IP][uf][5][0]*(q3-q2) - qfx[IP][uf][5][1]*(q1-q2));
	}
    
    if(blend)
    {
    set_weno_weights(2,teno_ct);

    SLICELOOP1
    {
    const double sh = MAX(share(i,j),share(i+1,j));

        if(sh>0.0)
        lim_face(lim_coef_load(p->DXP,p->DXN,IP),f(i-1,j),f(i,j),f(i+1,j),f(i+2,j),fs(i,j),fn(i,j));

        if(sh<1.0)
        {
        iqmin_sl(p,f);
        is_min_x();
        weight_min_x();

        fs(i,j) = sh*fs(i,j) + (1.0-sh)*
                ( w1x*(q4 + qfx[IP][uf][0][0]*(q3-q4) - qfx[IP][uf][0][1]*(q5-q4))
                + w2x*(q3 + qfx[IP][uf][1][0]*(q4-q3) - qfx[IP][uf][1][1]*(q2-q3))
                + w3x*(q2 + qfx[IP][uf][2][0]*(q1-q2) + qfx[IP][uf][2][1]*(q3-q2)));

        iqmax_sl(p,f);
        is_max_x();
        weight_max_x();

        fn(i,j) = sh*fn(i,j) + (1.0-sh)*
                ( w1x*(q4 + qfx[IP][uf][3][0]*(q3-q4) + qfx[IP][uf][3][1]*(q5-q4))
                + w2x*(q3 + qfx[IP][uf][4][0]*(q2-q3) - qfx[IP][uf][4][1]*(q4-q3))
                + w3x*(q2 + qfx[IP][uf][5][0]*(q3-q2) - qfx[IP][uf][5][1]*(q1-q2)));
        }
    }

    set_weno_weights(1,teno_ct);
    }

    // wetting and drying: a stencil with a dry cell (eta = film - depth there, metres above the
    // water level on a bank) takes the limited slope of the wet cells instead (wetdry_x)
    wetdry_x(p,f,fs,fn);
    
    // no halo exchange of fs, fn: the face states are only read at their own face
}

void nhflow_reconstruct_weno::reconstruct_2D_y(lexer* p, ghostcell *pgc, fdm_nhf*, slice& f, slice &fe, slice &fw)
{
    uf=0;
    vf=0;
    wf=0;
    
    if(p->j_dir==1)
    SLICELOOP2
	{
	jqmin_sl(p,f);
	is_min_y();
	weight_min_y();
	
	fe(i,j) = w1y*(q4 + qfy[JP][vf][0][0]*(q3-q4) - qfy[JP][vf][0][1]*(q5-q4))
    
            + w2y*(q3 + qfy[JP][vf][1][0]*(q4-q3) - qfy[JP][vf][1][1]*(q2-q3))
          
            + w3y*(q2 + qfy[JP][vf][2][0]*(q1-q2) + qfy[JP][vf][2][1]*(q3-q2));

	jqmax_sl(p,f);
	is_max_y();
	weight_max_y();
	
	fw(i,j) = w1y*(q4 + qfy[JP][vf][3][0]*(q3-q4) + qfy[JP][vf][3][1]*(q5-q4))
    
            + w2y*(q3 + qfy[JP][vf][4][0]*(q2-q3) - qfy[JP][vf][4][1]*(q4-q3))
          
            + w3y*(q2 + qfy[JP][vf][5][0]*(q3-q2) - qfy[JP][vf][5][1]*(q1-q2));
	}
    
    if(blend && p->j_dir==1)
    {
    set_weno_weights(2,teno_ct);

    SLICELOOP2
    {
    const double sh = MAX(share(i,j),share(i,j+1));

        if(sh>0.0)
        lim_face(lim_coef_load(p->DYP,p->DYN,JP),f(i,j-1),f(i,j),f(i,j+1),f(i,j+2),fe(i,j),fw(i,j));

        if(sh<1.0)
        {
        jqmin_sl(p,f);
        is_min_y();
        weight_min_y();

        fe(i,j) = sh*fe(i,j) + (1.0-sh)*
                ( w1y*(q4 + qfy[JP][vf][0][0]*(q3-q4) - qfy[JP][vf][0][1]*(q5-q4))
                + w2y*(q3 + qfy[JP][vf][1][0]*(q4-q3) - qfy[JP][vf][1][1]*(q2-q3))
                + w3y*(q2 + qfy[JP][vf][2][0]*(q1-q2) + qfy[JP][vf][2][1]*(q3-q2)));

        jqmax_sl(p,f);
        is_max_y();
        weight_max_y();

        fw(i,j) = sh*fw(i,j) + (1.0-sh)*
                ( w1y*(q4 + qfy[JP][vf][3][0]*(q3-q4) + qfy[JP][vf][3][1]*(q5-q4))
                + w2y*(q3 + qfy[JP][vf][4][0]*(q2-q3) - qfy[JP][vf][4][1]*(q4-q3))
                + w3y*(q2 + qfy[JP][vf][5][0]*(q3-q2) - qfy[JP][vf][5][1]*(q1-q2)));
        }
    }

    set_weno_weights(1,teno_ct);
    }

    if(p->j_dir==1)
    wetdry_y(p,f,fe,fw);
    
    // no halo exchange of fe, fw: the face states are only read at their own face
}

void nhflow_reconstruct_weno::reconstruct_2D_WL(lexer* p, ghostcell *pgc, fdm_nhf *d)
{
    // water level  
    SLICELOOP1
    d->dfx(i,j) = 0.5*(d->depth(i+1,j)+d->depth(i,j));
    
    SLICELOOP2
    d->dfy(i,j) = 0.5*(d->depth(i,j+1)+d->depth(i,j));
    
    pgc->gcsl_start1(p,d->dfx,1);
    pgc->gcsl_start2(p,d->dfy,1);

    
    SLICELOOP1
    {
    d->Ds(i,j) = MAX(d->ETAs(i,j) + 0.5*(d->depth(i+1,j)+d->depth(i,j)), p->A544);
    d->Dn(i,j) = MAX(d->ETAn(i,j) + 0.5*(d->depth(i+1,j)+d->depth(i,j)), p->A544);
    }
    
    SLICELOOP2
    {
    d->De(i,j) = MAX(d->ETAe(i,j)  + 0.5*(d->depth(i,j+1)+d->depth(i,j)), p->A544);
    d->Dw(i,j) = MAX(d->ETAw(i,j)  + 0.5*(d->depth(i,j+1)+d->depth(i,j)), p->A544);
    }
    
    // no halo exchange of d->Ds, d->Dn, d->De, d->Dw: the face states are only read at their own face
}

// ---------------------------------------------------------------------------
// WENO5 face reconstruction kernel, identical arithmetic to
// iqmin/is_min/weight_min + iqmax/is_max/weight_max, but with all state in
// registers and the (i- or j-dependent) coefficients hoisted out of the
// inner k loop. k is contiguous in memory, so the inner loop streams.
// ---------------------------------------------------------------------------
#define WCHUNK 32

namespace
{
struct weno_coef
{
    double qf[6][2];
    double isf[6][3];
    double cf[6];
};

static inline __attribute__((always_inline)) void weno_coef_load(weno_coef &c, double ***QF, double ***ISF, double **CF, int dir)
{
    for(int r=0;r<6;++r)
    {
    c.qf[r][0]=QF[dir][r][0];
    c.qf[r][1]=QF[dir][r][1];
    c.isf[r][0]=ISF[dir][r][0];
    c.isf[r][1]=ISF[dir][r][1];
    c.isf[r][2]=ISF[dir][r][2];
    c.cf[r]=CF[dir][r];
    }
}

// sub-stencil set s=0 (min / left state) or s=3 (max / right state)
static inline __attribute__((always_inline)) void weno_is(const weno_coef &c, int s, double q1, double q2, double q3, double q4, double q5,
                    double &is1, double &is2, double &is3)
{
    const double dq12 = q1 - q2;
    const double dq23 = q2 - q3;
    const double dq32 = q3 - q2;
    const double dq34 = q3 - q4;
    const double dq43 = q4 - q3;
    const double dq54 = q5 - q4;

    is1 = c.isf[s+0][0]*dq54*dq54 + c.isf[s+0][1]*(dq54)*(dq34) + c.isf[s+0][2]*dq34*dq34;
    is2 = c.isf[s+1][0]*dq23*dq23 + c.isf[s+1][1]*(dq43)*(dq23) + c.isf[s+1][2]*dq43*dq43;
    is3 = c.isf[s+2][0]*dq12*dq12 + c.isf[s+2][1]*(dq32)*(dq12) + c.isf[s+2][2]*dq32*dq32;
}

template<int WT>
static inline __attribute__((always_inline)) void weno_w(const weno_coef &c, int s, double epsilon, double psi, double ct, double is1, double is2, double is3,
                   double &w1, double &w2, double &w3)
{
    if constexpr(WT!=0)
    {
    weno_weights_zt(WT,ct,psi,c.cf[s+0],c.cf[s+1],c.cf[s+2],is1,is2,is3,w1,w2,w3);
    return;
    }
    
    const double a1 = is1 + psi;
    const double a2 = is2 + psi;
    const double a3 = is3 + psi;

    w1 = c.cf[s+0]/(epsilon + (a1*a1)*(c.cf[s+0]/(a1*a1) + c.cf[s+1]/(a2*a2) + c.cf[s+2]/(a3*a3)));
    w2 = c.cf[s+1]/(epsilon + (a2*a2)*(c.cf[s+0]/(a1*a1) + c.cf[s+1]/(a2*a2) + c.cf[s+2]/(a3*a3)));
    w3 = c.cf[s+2]/(epsilon + (a3*a3)*(c.cf[s+0]/(a1*a1) + c.cf[s+1]/(a2*a2) + c.cf[s+2]/(a3*a3)));
}

// left state at face i+1/2 from F[-2..2], right state from F[-1..3] (stride st)
template<int WT>
static inline __attribute__((always_inline)) void weno_face(const weno_coef &c, double epsilon, double psi, double ct, const double *F, long st,
                      double &fs, double &fn)
{
    double is1,is2,is3,w1,w2,w3;

    // left (min)
    {
    const double q1=F[-2*st], q2=F[-st], q3=F[0], q4=F[st], q5=F[2*st];
    weno_is(c,0,q1,q2,q3,q4,q5,is1,is2,is3);
    weno_w<WT>(c,0,epsilon,psi,ct,is1,is2,is3,w1,w2,w3);

    fs =  w1*(q4 + c.qf[0][0]*(q3-q4) - c.qf[0][1]*(q5-q4))
        + w2*(q3 + c.qf[1][0]*(q4-q3) - c.qf[1][1]*(q2-q3))
        + w3*(q2 + c.qf[2][0]*(q1-q2) + c.qf[2][1]*(q3-q2));
    }

    // right (max)
    {
    const double q1=F[-st], q2=F[0], q3=F[st], q4=F[2*st], q5=F[3*st];
    weno_is(c,3,q1,q2,q3,q4,q5,is1,is2,is3);
    weno_w<WT>(c,3,epsilon,psi,ct,is1,is2,is3,w1,w2,w3);

    fn =  w1*(q4 + c.qf[3][0]*(q3-q4) + c.qf[3][1]*(q5-q4))
        + w2*(q3 + c.qf[4][0]*(q2-q3) - c.qf[4][1]*(q4-q3))
        + w3*(q2 + c.qf[5][0]*(q3-q2) - c.qf[5][1]*(q1-q2));
    }
}

// A 527 3, one column: limited value for a share of 1, TENO5 for 0, else both, mixed
static inline void weno_blend(const weno_coef &c, const lim_coef &l, double epsilon, double psi, double ct, const double *F, long st, int kn, double sh,
                      double *ts, double *tn)
{
    if(sh>=1.0)
    {
    for(int kk=0; kk<kn; ++kk)
    lim_face(l, F[kk-st], F[kk], F[kk+st], F[kk+2*st], ts[kk], tn[kk]);
    return;
    }

    for(int kk=0; kk<kn; ++kk)
    weno_face<2>(c, epsilon, psi, ct, F+kk, st, ts[kk], tn[kk]);

    if(sh>0.0)
    for(int kk=0; kk<kn; ++kk)
    {
    double fs,fn;
    lim_face(l, F[kk-st], F[kk], F[kk+st], F[kk+2*st], fs, fn);
    ts[kk] = sh*fs + (1.0-sh)*ts[kk];
    tn[kk] = sh*fn + (1.0-sh)*tn[kk];
    }
}
}

void nhflow_reconstruct_weno::reconstruct_3D_x(lexer* p, ghostcell *pgc, fdm_nhf *d, double *Fx, double *Fs, double *Fn)
{
    uf=0;
    vf=0;
    wf=0;

    const long sti = long(p->jmax)*long(p->kmax);
    const double eps_ = epsilon, psi_ = psi, ct_ = teno_ct;
    const int wt_ = wtype;
    const int *__restrict flag = p->flag1;
    weno_coef c;

    for(i=0; i<p->knox-p->ulast; ++i)
    {
    weno_coef_load(c, qfx[IP], isfx[IP], cfx[IP], uf);
    const lim_coef l = lim_coef_load(p->DXP,p->DXN,IP);

        for(j=0; j<p->knoy; ++j)
        {
        k=0;
        const long n0 = IJK;
        const int nk = p->knoz;

            // two passes per chunk: pure (vectorisable) evaluation, then masked store
            for(int k0=0; k0<nk; k0+=WCHUNK)
            {
            const int kn = (nk-k0<WCHUNK) ? nk-k0 : WCHUNK;
            double ts[WCHUNK], tn[WCHUNK];

                // weight type is fixed per run: branch per chunk, inner loops stay branch-free
                if(blend)
                weno_blend(c, l, eps_, psi_, ct_, Fx+n0+k0, sti, kn, MAX(share(i,j),share(i+1,j)), ts, tn);
                else if(wt_==0)
                for(int kk=0; kk<kn; ++kk)
                weno_face<0>(c, eps_, psi_, ct_, Fx+n0+k0+kk, sti, ts[kk], tn[kk]);
                else if(wt_==1)
                for(int kk=0; kk<kn; ++kk)
                weno_face<1>(c, eps_, psi_, ct_, Fx+n0+k0+kk, sti, ts[kk], tn[kk]);
                else
                for(int kk=0; kk<kn; ++kk)
                weno_face<2>(c, eps_, psi_, ct_, Fx+n0+k0+kk, sti, ts[kk], tn[kk]);

                for(int kk=0; kk<kn; ++kk)
                {
                const long n = n0 + k0 + kk;
                if(flag[n]>0)
                {
                Fs[n] = ts[kk];
                Fn[n] = tn[kk];
                }
                }
            }
        }
    }
    
    // no halo exchange of Fs, Fn: the face states are only read at their own face
}

void nhflow_reconstruct_weno::reconstruct_3D_y(lexer* p, ghostcell *pgc, fdm_nhf *d, double *Fy, double *Fe, double *Fw)
{
    uf=0;
    vf=0;
    wf=0;
    
    if(p->j_dir==1)
    {
    const long stj = long(p->kmax);
    const double eps_ = epsilon, psi_ = psi, ct_ = teno_ct;
    const int wt_ = wtype;
    const int *__restrict flag = p->flag2;
    weno_coef c;

    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy-p->vlast; ++j)
    {
    weno_coef_load(c, qfy[JP], isfy[JP], cfy[JP], vf);
    const lim_coef l = lim_coef_load(p->DYP,p->DYN,JP);

        k=0;
        const long n0 = IJK;
        const int nk = p->knoz;

            // two passes per chunk: pure (vectorisable) evaluation, then masked store
            for(int k0=0; k0<nk; k0+=WCHUNK)
            {
            const int kn = (nk-k0<WCHUNK) ? nk-k0 : WCHUNK;
            double ts[WCHUNK], tn[WCHUNK];

                // weight type is fixed per run: branch per chunk, inner loops stay branch-free
                if(blend)
                weno_blend(c, l, eps_, psi_, ct_, Fy+n0+k0, stj, kn, MAX(share(i,j),share(i,j+1)), ts, tn);
                else if(wt_==0)
                for(int kk=0; kk<kn; ++kk)
                weno_face<0>(c, eps_, psi_, ct_, Fy+n0+k0+kk, stj, ts[kk], tn[kk]);
                else if(wt_==1)
                for(int kk=0; kk<kn; ++kk)
                weno_face<1>(c, eps_, psi_, ct_, Fy+n0+k0+kk, stj, ts[kk], tn[kk]);
                else
                for(int kk=0; kk<kn; ++kk)
                weno_face<2>(c, eps_, psi_, ct_, Fy+n0+k0+kk, stj, ts[kk], tn[kk]);

                for(int kk=0; kk<kn; ++kk)
                {
                const long n = n0 + k0 + kk;
                if(flag[n]>0)
                {
                Fe[n] = ts[kk];
                Fw[n] = tn[kk];
                }
                }
            }
    }
    }
    
    // no halo exchange of Fe, Fw: the face states are only read at their own face
}

void nhflow_reconstruct_weno::reconstruct_3D_z(lexer* p, ghostcell *pgc, fdm_nhf *d, double *Fz, double *Fb, double *Ft)
{
    if(p->A514==4)
    {
        // gradient
        LOOP
        DFDX[IJK] = 0.0;
        
        LOOP
        WETDRY
        {
        dfdz_plus = (Fz[IJKp1] - Fz[IJK])/p->DZP[KP];
        dfdz_min  = (Fz[IJK] - Fz[IJKm1])/p->DZP[KM1];
        
        DFDX[IJK] = limiter(dfdz_plus,dfdz_min);
        }
        
        pgc->start3V(p,DFDX,1);
        
        // reconstruct
        WLOOP 
        {
        Fb[IJK] = (Fz[IJK]    + 0.5*p->DZN[KP]*DFDX[IJK]); 
        Ft[IJK] = (Fz[IJKp1]  - 0.5*p->DZN[KP1]*DFDX[IJKp1]);
        }
    }
   
    if(p->A514==5)
    {
        WLOOP
        {
        // left
        kqmin(p,Fz);
        is_min_z();
        weight_min_z();

        Fb[IJK] =     w1z*(q4 + qfz[KP][wf][0][0]*(q3-q4) - qfz[KP][wf][0][1]*(q5-q4))
        
                    + w2z*(q3 + qfz[KP][wf][1][0]*(q4-q3) - qfz[KP][wf][1][1]*(q2-q3))
              
                    + w3z*(q2 + qfz[KP][wf][2][0]*(q1-q2) + qfz[KP][wf][2][1]*(q3-q2));
        
        // right
        kqmax(p,Fz);
        is_max_z();
        weight_max_z();
        
        Ft[IJK] =     w1z*(q4 + qfz[KP][wf][3][0]*(q3-q4) + qfz[KP][wf][3][1]*(q5-q4))
        
                    + w2z*(q3 + qfz[KP][wf][4][0]*(q2-q3) - qfz[KP][wf][4][1]*(q4-q3))
              
                    + w3z*(q2 + qfz[KP][wf][5][0]*(q3-q2) - qfz[KP][wf][5][1]*(q1-q2));
        }
    }
    
    // no halo exchange of Fb, Ft: the face states are only read at their own face
}

void nhflow_reconstruct_weno::iqmin(lexer *p, double *F)
{	 
    q1 = F[Im2JK];
    q2 = F[Im1JK];
    q3 = F[IJK];
    q4 = F[Ip1JK];
    q5 = F[Ip2JK];
}

void nhflow_reconstruct_weno::jqmin(lexer *p, double *F)
{
    q1 = F[IJm2K];
    q2 = F[IJm1K];
    q3 = F[IJK];
    q4 = F[IJp1K];
    q5 = F[IJp2K];
}

void nhflow_reconstruct_weno::kqmin(lexer *p, double *F)
{
    q1 = F[IJKm2];
    q2 = F[IJKm1];
    q3 = F[IJK];
    q4 = F[IJKp1];
    q5 = F[IJKp2];
}

void nhflow_reconstruct_weno::iqmax(lexer *p, double *F)
{
    q1 = F[Im1JK];
    q2 = F[IJK];
    q3 = F[Ip1JK];
    q4 = F[Ip2JK];
    q5 = F[Ip3JK];
}

void nhflow_reconstruct_weno::jqmax(lexer *p, double *F)
{
    q1 = F[IJm1K];
    q2 = F[IJK];
    q3 = F[IJp1K];
    q4 = F[IJp2K];
    q5 = F[IJp3K];
}

void nhflow_reconstruct_weno::kqmax(lexer *p, double *F)
{
	q1 = F[IJKm1];
    q2 = F[IJK];
    q3 = F[IJKp1];
    q4 = F[IJKp2];
    q5 = F[IJKp3];
}

void nhflow_reconstruct_weno::iqmin_sl(lexer *p, slice& f)
{	
	q1 = f(i-2,j);
	q2 = f(i-1,j);
	q3 = f(i,j);
	q4 = f(i+1,j);
	q5 = f(i+2,j);
}

void nhflow_reconstruct_weno::jqmin_sl(lexer *p, slice& f)
{
	q1 = f(i,j-2);
	q2 = f(i,j-1);
	q3 = f(i,j);
	q4 = f(i,j+1);
	q5 = f(i,j+2);
}

void nhflow_reconstruct_weno::iqmax_sl(lexer *p, slice& f)
{
	q1 = f(i-1,j);
	q2 = f(i,j);
	q3 = f(i+1,j);
	q4 = f(i+2,j);
	q5 = f(i+3,j);
}

void nhflow_reconstruct_weno::jqmax_sl(lexer *p, slice& f)
{
	q1 = f(i,j-1);
	q2 = f(i,j);
	q3 = f(i,j+1);
	q4 = f(i,j+2);
	q5 = f(i,j+3);
}

// The face states of eta next to dry cells.  A dry cell holds eta = A 544 - depth: on a bank that is the bank
// height above the water level, so a five-cell stencil across the shoreline sees a jump of metres and the WENO
// state of a wet face is off by up to centimetres even with the lake at rest; the hydrostatic pressure of the
// face (0.5 g eta^2 + g eta d) then drives the water in the shallow cells along the bank (several m/s in the
// Tagus estuary at rest).  Where the stencil of a face state holds a dry cell (left state i-2..i+2, right state
// i-1..i+3), the state is the one of nhflow_reconstruct_hires instead: the cell value with the van Leer slope,
// zero in a dry cell and next to one.  Away from the shore nothing changes.
double nhflow_reconstruct_weno::slope_wd(lexer *p, double fm, double f0, double fp, double dm, double dp, int ii, int jj)
{
    const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
    if(p->wet[q]==0 || p->wet[q+p->jmax]==0 || p->wet[q-p->jmax]==0 || (p->j_dir==1 && (p->wet[q+1]==0 || p->wet[q-1]==0)))
    return 0.0;

    const double v1 = (fp-f0)/dp;
    const double v2 = (f0-fm)/dm;
    double d = fabs(v1) + fabs(v2);
    d = fabs(d)>1.0e-10 ? d : 1.0e10;
    return (v1*fabs(v2) + fabs(v1)*v2)/d;
}

void nhflow_reconstruct_weno::wetdry_x(lexer *p, slice &f, slice &fs, slice &fn)
{
    auto wetrun = [&](int a, int b)
    {
        for(int q=a; q<=b; ++q)
        if(p->wet[(q-p->imin)*p->jmax + (j-p->jmin)]==0)
        return false;
        return true;
    };

    SLICELOOP1
    {
        if(!wetrun(i-2,i+2))
        fs(i,j) = f(i,j) + 0.5*p->DXN[IP]*slope_wd(p,f(i-1,j),f(i,j),f(i+1,j),p->DXP[IM1],p->DXP[IP],i,j);

        if(!wetrun(i-1,i+3))
        fn(i,j) = f(i+1,j) - 0.5*p->DXN[IP1]*slope_wd(p,f(i,j),f(i+1,j),f(i+2,j),p->DXP[IP],p->DXP[IP1],i+1,j);
    }
}

void nhflow_reconstruct_weno::wetdry_y(lexer *p, slice &f, slice &fe, slice &fw)
{
    auto wetrun = [&](int a, int b)
    {
        for(int q=a; q<=b; ++q)
        if(p->wet[(i-p->imin)*p->jmax + (q-p->jmin)]==0)
        return false;
        return true;
    };

    SLICELOOP2
    {
        if(!wetrun(j-2,j+2))
        fe(i,j) = f(i,j) + 0.5*p->DYN[JP]*slope_wd(p,f(i,j-1),f(i,j),f(i,j+1),p->DYP[JM1],p->DYP[JP],i,j);

        if(!wetrun(j-1,j+3))
        fw(i,j) = f(i,j+1) - 0.5*p->DYN[JP1]*slope_wd(p,f(i,j),f(i,j+1),f(i,j+2),p->DYP[JP],p->DYP[JP1],i,j+1);
    }
}

double nhflow_reconstruct_weno::limiter(double v1, double v2)
{
    val=0.0;
    
    r=v2/(fabs(v1)>1.0e-10?v1:1.0e20);

    if(r<0.0)
    phi = 0.0;
    
    if(r>=0.0 && r<0.5)
    phi = 2.0*r;
    
    if(r>=0.5 && r<1.0)
    phi = 1.0;
    
    if(r>=1.0)
    phi = MIN(MIN(r,2.0), 2.0/(1.0+r));
    
    val = 0.5*phi*(v1+v2);

    
    return val;
}

