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

#include"wave_lib_irregular_1st.h"
#include<map>
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include<cmath>
#include"wave_lib_fastexp.h"
#include"wave_lib_eta_series.h"

// Expose glibc's libmvec vector variants (normally only with -ffast-math).
// Used only when compiled with -fopenmp-simd; otherwise these are no-ops.
// glibc only (__GLIBC__ comes with <cmath>): glibc declares these functions as non-throwing, the
// macOS SDK does not, and clang rejects the noexcept redeclaration there; on macOS (no libmvec)
// the loops use the scalar functions.
#if (defined(_OPENMP) || defined(REEF3D_SIMD_MATH)) && defined(__GLIBC__)
extern "C" {
#pragma omp declare simd notinbranch
double sin(double) noexcept;
#pragma omp declare simd notinbranch
double cos(double) noexcept;
#pragma omp declare simd notinbranch
double cosh(double) noexcept;
#pragma omp declare simd notinbranch
double exp(double) noexcept;
}
#endif

wave_lib_irregular_1st::wave_lib_irregular_1st(lexer *p, ghostcell *pgc) : wave_lib_parameters(p,pgc) 
{ 
    parameters(p,pgc);
    
	if(p->B85!=4 && p->B85!=5 && p->B85!=6 && p->B92!=51)
	{
        irregular_parameters(p);
        
        if(p->B92==31)
        {
        amplitudes_irregular(p);

        phases_irregular(p);

        pgc->bcast_double(ei,p->wN,0);
        }
        
        if(p->B92==41)
        {
        amplitudes_focused(p);
        phases_focused(p);
        }
	}
    
    if(p->B92==51)
    {
    recon_read(p,pgc);
    recon_parameters(p,pgc);
    }
    
	if(p->B85==4 || p->B85==5 || p->B85==6)
	wavepackets_parameters(p);

    // Print components based on spectrum type
    if(p->B85==11 || p->B85==12)
        print_components_2d(p);
    else
    {
        print_components(p);

        // with directional spreading also the directions, in the format of the 2D spectra
        if(p->B130>0)
        print_components_2d(p);
    }
    
    
    if(p->mpirank==0)
    {
    cout<<"Wave_Lib: 1st-order irregular waves . ";
    if(p->B92==51)
    cout<<"wave_recon ";
    
    cout<<endl;
    
    cout<<"Hs: "<<p->wHs<<" Tp: "<<p->wTp<<" wp: "<<p->wwp<<" cp: "<<p->wC<<" water depth: "<<wdt<<endl;
    if(p->B92>40 && p->B92<50)
    cout<<"Focused Wave   xF: "<< p->B81_1 << " yF: " << p->B81_3 <<" tF: "<<p->B81_2<<endl;
    }
    
    singamma = sin((p->B105_1)*(PI/180.0));
    cosgamma = cos((p->B105_1)*(PI/180.0));

    p->Darray(sinhkd,p->wN);

    for(n=0;n<p->wN;++n)
    sinhkd[n] = sinh(ki[n]*wdt);
    
    // waves on a background (B 530): spectrum based irregular (31) and focused waves (41), reconstructed waves (51);
    // not the wave packets (B 85 4, 5, 6)
    bg_ok = p->B92==51 || ((p->B92==31 || p->B92==41) && p->B85!=4 && p->B85!=5 && p->B85!=6);
    
    // focused waves: the phase is k (x-xF) - omega (t-tF), so ei follows k (wave_comp_set) and the group
    // focuses at xF, tF on the background too
    if(bg_ok && p->B92==41)
    {
        foc_x.resize(p->wN);
        foc_e.resize(p->wN);
        
        for(n=0;n<p->wN;++n)
        {
        foc_x[n] = p->B130>0 ? cosbeta[n]*p->B81_1 + sinbeta[n]*p->B81_3 : p->B81_1;
        foc_e[n] = ei[n] - ki[n]*foc_x[n];
        }
    }
    
    bg_n = p->wN;
    bg_h = wdt;
    bg_Ai0.assign(Ai,Ai+bg_n);
    bg_si.assign(wi,wi+bg_n);
    bg_af.assign(bg_n,1.0);
    
    // evaluation without the lexer (iowave redesign, step 2): number of components and
    // spreading switch of this wave, as constructed
    Nw = p->wN;
    B130v = p->B130;
    
    // reconstructed waves with directions: evaluated as a directional sea
    if(recon_dir)
    B130v = 1;
}

wave_lib_irregular_1st::~wave_lib_irregular_1st()
{
}

// U -------------------------------------------------------------
double wave_lib_irregular_1st::wave_u(lexer *p, double x, double y, double z)
{
    vel=0.0;
	
	for(n=0;n<Nw;++n)
	Ti[n] = ki[n]*(cosbeta[n]*x + sinbeta[n]*y) - wi[n]*(p->wavetime) - ei[n];
	
	for(n=0;n<Nw;++n)
    vel += wi[n]*Ai[n]* (cosh(ki[n]*(wdt+z))/sinhkd[n] ) *cos(Ti[n]) * cosbeta[n];
    
    if(B130v==0)
    vel*=cosgamma;
    
    return vel;
}

double wave_lib_irregular_1st::wave_u_space_sin(lexer *p, double x, double y, double z, int n)
{
	T = sin(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));
	
    vel = wi[n]*Ai[n]* (cosh(ki[n]*(wdt+z))/sinhkd[n] ) * T * cosbeta[n];

    if(B130v==0)
    vel*=cosgamma;
    
    return vel;
}

double wave_lib_irregular_1st::wave_u_space_cos(lexer *p, double x, double y, double z, int qn)
{
	T = cos(ki[qn]*(cosbeta[qn]*x + sinbeta[qn]*y));
	
    vel = wi[qn]*Ai[qn]* (cosh(ki[qn]*(wdt+z))/sinhkd[qn] ) * T * cosbeta[qn];

    if(B130v==0)
    vel*=cosgamma;
    
    return vel;
}

double wave_lib_irregular_1st::wave_u_time_sin(lexer *p, int n)
{
	T = sin( -wi[n]*p->wavetime - ei[n]);
	
    return T;
}

double wave_lib_irregular_1st::wave_u_time_cos(lexer *p, int n)
{
    T = cos( -wi[n]*p->wavetime - ei[n]);
	
    return T;
}


// V -------------------------------------------------------------
double wave_lib_irregular_1st::wave_v(lexer *p, double x, double y, double z)
{
    vel=0.0;
	
	for(n=0;n<Nw;++n)
	Ti[n] = ki[n]*(cosbeta[n]*x + sinbeta[n]*y) - wi[n]*(p->wavetime) - ei[n];
	
	
	for(n=0;n<Nw;++n)
    vel += wi[n]*Ai[n]* (cosh(ki[n]*(wdt+z))/sinhkd[n] ) * cos(Ti[n]) * sinbeta[n];
	
    if(B130v==0)
    vel*=singamma;
    
    return vel;
}

double wave_lib_irregular_1st::wave_v_space_sin(lexer *p, double x, double y, double z, int n)
{
	T = sin(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));
	
    vel = wi[n]*Ai[n]* (cosh(ki[n]*(wdt+z))/sinhkd[n] ) * T * sinbeta[n];
	
    if(B130v==0)
    vel*=singamma;
    
    return vel;
}

double wave_lib_irregular_1st::wave_v_space_cos(lexer *p, double x, double y, double z, int n)
{
	T = cos(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));
	
    vel = wi[n]*Ai[n]* (cosh(ki[n]*(wdt+z))/sinhkd[n] ) * T * sinbeta[n];
	
    if(B130v==0)
    vel*=singamma;
    
    return vel;
}

double wave_lib_irregular_1st::wave_v_time_sin(lexer *p, int n)
{
	T = sin(- wi[n]*(p->wavetime) - ei[n]);
    
    return T;
}

double wave_lib_irregular_1st::wave_v_time_cos(lexer *p, int n)
{
	T = cos(- wi[n]*(p->wavetime) - ei[n]);
    
    return T;
}


// W -------------------------------------------------------------
double wave_lib_irregular_1st::wave_w(lexer *p, double x, double y, double z)
{
    vel=0.0;
	
	for(n=0;n<Nw;++n)
	Ti[n] = ki[n]*(cosbeta[n]*x + sinbeta[n]*y) - wi[n]*(p->wavetime) - ei[n];

	for(n=0;n<Nw;++n)
    vel += wi[n]*Ai[n]* (sinh(ki[n]*(wdt+z))/sinhkd[n]) * sin(Ti[n]);
	
    return vel;
}

double wave_lib_irregular_1st::wave_w_space_sin(lexer *p, double x, double y, double z, int n)
{
	T = sin(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));

    vel = wi[n]*Ai[n]* (sinh(ki[n]*(wdt+z))/sinhkd[n]) * T;
	
    return vel;
}

double wave_lib_irregular_1st::wave_w_space_cos(lexer *p, double x, double y, double z, int n)
{
	T = cos(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));

    vel = wi[n]*Ai[n]* (sinh(ki[n]*(wdt+z))/sinhkd[n]) * T;
	
    return vel;
}

double wave_lib_irregular_1st::wave_w_time_sin(lexer *p, int n)
{
	T = sin(- wi[n]*(p->wavetime) - ei[n]);

    return T;
}

double wave_lib_irregular_1st::wave_w_time_cos(lexer *p, int n)
{
	T = cos(- wi[n]*(p->wavetime) - ei[n]);

    return T;
}

// ETA -------------------------------------------------------------
double wave_lib_irregular_1st::wave_eta(lexer *p, double x, double y)
{
    // Local loop index/accumulator (the static increment::n and member eta
    // had to be spilled around every libm call) and a SIMD-able term loop:
    // with -fno-math-errno -fopenmp-simd GCC maps cos() to libmvec. The
    // components are still summed in the original order.
    const int N = Nw;
    const double t = p->wavetime;
    double *const __restrict T = Ti;
    
    #pragma omp simd
	for(int q=0;q<N;++q)
	T[q] = Ai[q]*cos(ki[q]*(cosbeta[q]*x + sinbeta[q]*y) - wi[q]*t - ei[q]);
    
    double acc=0.0;
	for(int q=0;q<N;++q)
    acc += T[q];
	
    eta = acc;
    return eta;
}

double wave_lib_irregular_1st::wave_eta_space_sin(lexer *p, double x, double y, int n)
{
	T = sin(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));

    eta =  Ai[n]*T;
	
    return eta;
}

double wave_lib_irregular_1st::wave_eta_space_cos(lexer *p, double x, double y, int n)
{
	T = cos(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));

    eta =  Ai[n]*T;
	
    return eta;
}

double wave_lib_irregular_1st::wave_eta_time_sin(lexer *p, int n)
{
	T = sin(-wi[n]*(p->wavetime) - ei[n]);
	
    return T;
}

double wave_lib_irregular_1st::wave_eta_time_cos(lexer *p, int n)
{
	T = cos(-wi[n]*(p->wavetime) - ei[n]);
	
    return T;
}

// FI -------------------------------------------------------------
double wave_lib_irregular_1st::wave_fi(lexer *p, double x, double y, double z)
{
    const int N = Nw;
    const double t = p->wavetime;
    const double zz = wdt+z;
    double *const __restrict T = Ti;
    
    #pragma omp simd
    for(int q=0;q<N;++q)
    T[q] = ((wi[q]*Ai[q])/ki[q])*(cosh(ki[q]*zz)/sinhkd[q] ) * sin(ki[q]*(cosbeta[q]*x + sinbeta[q]*y) - wi[q]*t - ei[q]);
    
    double acc=0.0;
    for(int q=0;q<N;++q)
    acc += T[q];
    
    fi = acc;
    return fi;
}
    

double wave_lib_irregular_1st::wave_fi_space_sin(lexer *p, double x, double y, double z, int n)
{
	T = sin(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));
	
    fi = ((wi[n]*Ai[n])/ki[n])*(cosh(ki[n]*(wdt+z))/sinhkd[n] ) * T;
    
    return fi;
}

double wave_lib_irregular_1st::wave_fi_space_cos(lexer *p, double x, double y, double z, int n)
{
    T = cos(ki[n]*(cosbeta[n]*x + sinbeta[n]*y));
	
    fi = ((wi[n]*Ai[n])/ki[n])*(cosh(ki[n]*(wdt+z))/sinhkd[n] ) * T;
    
    return fi;
}

double wave_lib_irregular_1st::wave_fi_time_sin(lexer *p, int n)
{
    T = sin( -wi[n]*p->wavetime - ei[n]);
	
    return T;
}

double wave_lib_irregular_1st::wave_fi_time_cos(lexer *p, int n)
{
    T = cos( -wi[n]*p->wavetime - ei[n]);
	
    return T;
}

void wave_lib_irregular_1st::parameters(lexer *p, ghostcell *pgc)
{

}

void wave_lib_irregular_1st::wave_prestep(lexer *p, ghostcell *pgc)
{
}

// ---- cached-point evaluation ------------------------------------------------
//
// phase_n(x,y,t) = a_n(x,y) + b_n(t),  a_n = k_n (cosbeta_n x + sinbeta_n y),
//                                       b_n = -w_n t - e_n
// cos/sin(a_n) are stored per registered cell, cos/sin(b_n) per step, and
// the sums use the angle-addition formulae. The depth functions are formed
// from one exp per cell and component:
//   cosh(k(d+z))/sinh(kd) = (e^{kz} + e^{-2kd} e^{-kz}) / (1 - e^{-2kd})
//   sinh(k(d+z))/sinh(kd) = (e^{kz} - e^{-2kd} e^{-kz}) / (1 - e^{-2kd})
// which is also better behaved for large kd than cosh()/sinh() directly.
// exp(k z) from wave_exp (wave_lib_fastexp.h, vectorised) while |k z| < 700,
// the sums over the components as SIMD reductions (#pragma omp simd with
// -fopenmp or -fopenmp-simd).
// Results agree with the plain functions to round-off (not bit-identical).

void wave_lib_irregular_1st::wave_cache_points(lexer *p, const std::vector<double> &x, const std::vector<double> &y)
{
    cache_x=x;
    cache_y=y;

    const int N=int(x.size());
    const int M=Nw;

    cS.assign(size_t(N)*M,0.0f);
    sS.assign(size_t(N)*M,0.0f);

    for(int q=0;q<N;++q)
    for(int m=0;m<M;++m)
    {
        const double a = ki[m]*(cosbeta[m]*x[q] + sinbeta[m]*y[q]);
        cS[size_t(q)*M+m] = float(cos(a));
        sS[size_t(q)*M+m] = float(sin(a));
    }

    cT.assign(M,0.0); sT.assign(M,0.0);
    em2kd.assign(M,0.0); invden.assign(M,0.0);
    Aeta.assign(M,0.0); Afi.assign(M,0.0); Au.assign(M,0.0); Av.assign(M,0.0); Aw.assign(M,0.0);

    for(int m=0;m<M;++m)
    {
        em2kd[m]  = exp(-2.0*ki[m]*wdt);
        invden[m] = 1.0/(1.0 - em2kd[m]);

        Aeta[m] = Ai[m];
        Afi[m]  = (wi[m]*Ai[m])/ki[m];
        Au[m]   = wi[m]*Ai[m]*cosbeta[m];
        Av[m]   = wi[m]*Ai[m]*sinbeta[m];
        Aw[m]   = wi[m]*Ai[m];
    }
    group_k();
    
    // points with the same phases (the cells across the crests of a unidirectional sea)
    zg.build(x,y,M,cosbeta,sinbeta,uKmax,wdt,cache_tag);

    cache_t=-1.0e300;
    ph_q=-1;
    
    // registered after a B 530 update: cached data from the current wave state
    if(bg_used)
    {
        bg_dirty = true;
        wave_comp_update();
    }
}

void wave_lib_irregular_1st::group_k()
{
    const int M=Nw;
    std::map<double,int> id;
    iu.assign(M,0);
    uK.clear(); uem.clear(); uinv.clear();

    for(int m=0;m<M;++m)
    {
        auto it = id.find(ki[m]);
        if(it==id.end())
        {
            it = id.emplace(ki[m],int(uK.size())).first;
            uK.push_back(ki[m]);
            uem.push_back(em2kd[m]);
            uinv.push_back(invden[m]);
        }
        iu[m] = it->second;
    }
    uch.assign(uK.size(),0.0);
    ush.assign(uK.size(),0.0);
    
    uKmax = 0.0;
    for(double kk : uK)
    uKmax = fmax(uKmax,kk);
    
    // every component its own k (unidirectional seas): the profiles are used directly,
    // otherwise expanded to the components (chm, shm)
    u_id = int(uK.size())==M;
    for(int m=0; m<M && u_id; ++m)
    u_id = iu[m]==m;
    
    chm.assign(M,0.0);
    shm.assign(M,0.0);
}

// cosh / sinh ratios at z of the distinct k (uch, ush)
void wave_lib_irregular_1st::vertical_u(double z)
{
    const int U=int(uK.size());
    const double *K=uK.data(), *em=uem.data(), *inv=uinv.data();
    double *c=uch.data(), *s=ush.data();

    if(uKmax*fabs(z) < 700.0)
    {
        #pragma omp simd
        for(int j=0;j<U;++j)
        {
            const double e = wave_exp(K[j]*z);
            const double r = em[j]/e;
            c[j] = (e + r)*inv[j];
            s[j] = (e - r)*inv[j];
        }
    }
    else
    for(int j=0;j<U;++j)
    {
        const double e = exp(K[j]*z);
        const double r = em[j]/e;
        c[j] = (e + r)*inv[j];
        s[j] = (e - r)*inv[j];
    }
}

// the ratios of vertical_u per component: unless every component has its own k, expanded to chm, shm
void wave_lib_irregular_1st::vertical_c(double z, const double *&ch, const double *&sh)
{
    vertical_u(z);

    const double *c=uch.data(), *s=ush.data();

    if(u_id)
    {
        ch = c;
        sh = s;
        return;
    }

    const int M=Nw;
    const int *g=iu.data();
    for(int m=0;m<M;++m)
    {
        chm[m] = c[g[m]];
        shm[m] = s[g[m]];
    }
    ch = chm.data();
    sh = shm.data();
}

void wave_lib_irregular_1st::cache_time(lexer *p)
{
    if(p->wavetime==cache_t)
    return;

    const int M=Nw;
    const double t=p->wavetime;

    for(int m=0;m<M;++m)
    {
        const double b = -wi[m]*t - ei[m];
        cT[m]=cos(b);
        sT[m]=sin(b);
    }

    cache_t=t;
}

double wave_lib_irregular_1st::wave_eta_c(lexer *p, int q)
{
    cache_time(p);
    
    return zg.eta(q,cache_t,[&](){ return eta_c(q); });
}

double wave_lib_irregular_1st::eta_c(int q)
{
    const int M=Nw;
    const float *cs=&cS[size_t(q)*M], *ss=&sS[size_t(q)*M];

    const double *A=Aeta.data(), *ct=cT.data(), *st=sT.data();

    double acc=0.0;
    #pragma omp simd reduction(+:acc)
    for(int m=0;m<M;++m)
    acc += A[m]*(cs[m]*ct[m] - ss[m]*st[m]);      // cos(a+b)

    return acc;
}

double wave_lib_irregular_1st::wave_fi_c(lexer *p, int q, double z)
{
    cache_time(p);
    
    return zg.fi(q,cache_t,z,[&](double zz){ return fi_c(q,zz); });
}

double wave_lib_irregular_1st::fi_c(int q, double z)
{
    const int M=Nw;
    const float *cs=&cS[size_t(q)*M], *ss=&sS[size_t(q)*M];
    const double *ch, *sh;
    vertical_c(z,ch,sh);
    const double *A=Afi.data(), *ct=cT.data(), *st=sT.data();

    double acc=0.0;
    #pragma omp simd reduction(+:acc)
    for(int m=0;m<M;++m)
    acc += A[m]*ch[m]*(ss[m]*ct[m] + cs[m]*st[m]);                // cosh ratio, sin(a+b)

    return acc;
}

double wave_lib_irregular_1st::wave_u_c(lexer *p, int q, double z)
{
    cache_time(p);

    const int M=Nw;
    const float *cs=&cS[size_t(q)*M], *ss=&sS[size_t(q)*M];
    const double *ch, *sh;
    vertical_c(z,ch,sh);
    const double *A=Au.data(), *ct=cT.data(), *st=sT.data();

    double acc=0.0;
    #pragma omp simd reduction(+:acc)
    for(int m=0;m<M;++m)
    acc += A[m]*ch[m]*(cs[m]*ct[m] - ss[m]*st[m]);

    if(B130v==0)
    acc*=cosgamma;

    return acc;
}

double wave_lib_irregular_1st::wave_v_c(lexer *p, int q, double z)
{
    cache_time(p);

    const int M=Nw;
    const float *cs=&cS[size_t(q)*M], *ss=&sS[size_t(q)*M];
    const double *ch, *sh;
    vertical_c(z,ch,sh);
    const double *A=Av.data(), *ct=cT.data(), *st=sT.data();

    double acc=0.0;
    #pragma omp simd reduction(+:acc)
    for(int m=0;m<M;++m)
    acc += A[m]*ch[m]*(cs[m]*ct[m] - ss[m]*st[m]);

    if(B130v==0)
    acc*=singamma;

    return acc;
}

double wave_lib_irregular_1st::wave_w_c(lexer *p, int q, double z)
{
    cache_time(p);

    const int M=Nw;
    const float *cs=&cS[size_t(q)*M], *ss=&sS[size_t(q)*M];
    const double *ch, *sh;
    vertical_c(z,ch,sh);
    const double *A=Aw.data(), *ct=cT.data(), *st=sT.data();

    double acc=0.0;
    #pragma omp simd reduction(+:acc)
    for(int m=0;m<M;++m)
    acc += A[m]*sh[m]*(ss[m]*ct[m] + cs[m]*st[m]);   // sinh ratio, sin(a+b)

    return acc;
}

void wave_lib_irregular_1st::wave_uvw_c(lexer *p, int q, double z, double &u, double &v, double &w)
{
    cache_time(p);
    
    // the table of the group (unrotated), or directly
    const bool jd = p->j_dir==1;
    auto ev = [&](double zz, double &uu, double &vv, double &ww){ uvw_c(q,zz,jd,uu,vv,ww); };
    
    if(!zg.uvw(q,cache_t,z,jd ? 3 : 1,ev,u,v,w))
    ev(z,u,v,w);

    if(B130v==0)
    {
        u*=cosgamma;
        v*=singamma;
    }
}

void wave_lib_irregular_1st::uvw_c(int q, double z, bool jd, double &u, double &v, double &w)
{
    const int U=int(uK.size());

    // the column once for its levels: the amplitudes times the phases, summed over the components with the same k (the
    // directions of a directional sea). The sum at a level then runs over the distinct k alone, e.g. 36 of them instead
    // of 36 x 9 components
    if(q!=ph_q || cache_t!=ph_t || int(ph_u.size())!=U)
    {
        const int M=Nw;
        const float *cs=&cS[size_t(q)*M], *ss=&sS[size_t(q)*M];
        const double *A1=Au.data(), *A2=Av.data(), *A3=Aw.data();
        const int *g=iu.data();

        ph_u.assign(U,0.0);
        ph_v.assign(U,0.0);
        ph_w.assign(U,0.0);

        for(int m=0;m<M;++m)
        {
        const double pc = cs[m]*cT[m] - ss[m]*sT[m];
        const double ps = ss[m]*cT[m] + cs[m]*sT[m];
        ph_u[g[m]] += A1[m]*pc;
        ph_v[g[m]] += A2[m]*pc;
        ph_w[g[m]] += A3[m]*ps;
        }

        ph_q = q;
        ph_t = cache_t;
    }

    vertical_u(z);

    const double *c=uch.data(), *s=ush.data();
    const double *pu=ph_u.data(), *pv=ph_v.data(), *pw=ph_w.data();

    double au=0.0, av=0.0, aw=0.0;

    if(jd)
    {
        #pragma omp simd reduction(+:au,av,aw)
        for(int j=0;j<U;++j)
        {
            au += c[j]*pu[j];
            av += c[j]*pv[j];
            aw += s[j]*pw[j];
        }
    }
    else
    {
        // 2D: v is not used (iowave)
        #pragma omp simd reduction(+:au,aw)
        for(int j=0;j<U;++j)
        {
            au += c[j]*pu[j];
            aw += s[j]*pw[j];
        }
    }

    u=au; v=av; w=aw;
}

// eta at one point for the times tv (iowave::timeseries): the components as harmonics,
// A cos(k.x - e - w t) = A cos(k.x - e) cos(w t) + A sin(k.x - e) sin(w t)
void wave_lib_irregular_1st::wave_eta_series(lexer *p, double x, double y, const std::vector<double> &tv, std::vector<double> &ev)
{
    const int N=Nw;
    std::vector<double> W(N), ar(N), ai(N);
    
    for(int q=0;q<N;++q)
    {
        const double ph = ki[q]*(cosbeta[q]*x + sinbeta[q]*y) - ei[q];
        W[q] = wi[q];
        ar[q] = Ai[q]*cos(ph);
        ai[q] = Ai[q]*sin(ph);
    }
    
    wave_eta_harmonics(W,ar,ai,tv,ev);
}

// ---------------------------------------------------------------------
// waves on a background (iowave B 530, wave_lib.h)
// ---------------------------------------------------------------------

void wave_lib_irregular_1st::wave_comp(int n, double &k, double &omega, double &sigma, double &b, double &af) const
{
    k = ki[n];
    omega = wi[n];
    sigma = bg_si[n];
    b = beta[n];
    af = bg_af[n];
}

// direction of component n in the wave frame (I 30 2): the same cosbeta/sinbeta as the decomposed
// space parts use, so the direction matches the evaluated wave
double wave_lib_irregular_1st::wave_comp_dir(int n) const
{
    if(n<0 || n>=Nw)
    return 0.0;
    
    return atan2(sinbeta[n],cosbeta[n]);
}

void wave_lib_irregular_1st::wave_comp_set(int n, double k, double sigma, double af)
{
    if(k==ki[n] && sigma==bg_si[n] && af==bg_af[n])
    return;
    
    bg_used = true;
    ki[n] = k;
    bg_si[n] = sigma;
    bg_af[n] = af;
    Ai[n] = bg_Ai0[n]*af;
    
    if(!foc_x.empty())
    ei[n] = k*foc_x[n] + foc_e[n];
    
    bg_dirty = true;
}

void wave_lib_irregular_1st::wave_depth_set(double h)
{
    if(h==bg_h)
    return;
    
    bg_used = true;
    bg_h = h;
    bg_dirty = true;
}

void wave_lib_irregular_1st::wave_comp_update()
{
    if(!bg_dirty)
    return;
    
    bg_dirty = false;
    
    // direct evaluation: omega A cosh(k (wdt+z)) / sinhkd = sigma A cosh(k (wdt+z)) / sinh(k h_eff)
    for(int m=0; m<bg_n; ++m)
    sinhkd[m] = sinh(ki[m]*bg_h)*wi[m]/bg_si[m];
    
    // cached evaluation: spatial phases with the new k, cosh(k (wdt+z))/sinh(k h_eff)
    //   = (exp(k z) + exp(-2 k wdt) exp(-k z)) exp(k (wdt-h_eff)) / (1 - exp(-2 k h_eff))
    if(em2kd.empty())
    return;
    
    const int N = int(cache_x.size());
    const int M = bg_n;
    ph_q = -1;   // column phases with the new k
    
    if(!foc_x.empty())
    cache_t = -1.0e300;   // the time phases hold ei, which follows k
    
    {
    // k cos(beta), k sin(beta)
    std::vector<double> kx(M), ky(M);
    double kmax=0.0, rmax=0.0;
    for(int m=0;m<M;++m)
    {
        kx[m] = ki[m]*cosbeta[m];
        ky[m] = ki[m]*sinbeta[m];
        kmax = fmax(kmax,fabs(ki[m]));
    }
    for(int q=0;q<N;++q)
    rmax = fmax(rmax,fabs(cache_x[q])+fabs(cache_y[q]));

    const double *kxp=kx.data(), *kyp=ky.data();
    const bool fast = kmax*rmax<1.0e6;     // the range of wave_sincos

    for(int q=0;q<N;++q)
    {
        const double xq=cache_x[q], yq=cache_y[q];
        float *c=&cS[size_t(q)*M], *s=&sS[size_t(q)*M];

        if(fast)
        {
            #pragma omp simd
            for(int m=0;m<M;++m)
            {
            double sn,cs;
            wave_sincos(kxp[m]*xq + kyp[m]*yq,sn,cs);
            c[m] = float(cs);
            s[m] = float(sn);
            }
        }
        else
        for(int m=0;m<M;++m)
        {
            const double a = kxp[m]*xq + kyp[m]*yq;
            c[m] = float(cos(a));
            s[m] = float(sin(a));
        }
    }
    }

    for(int m=0;m<M;++m)
    {
        em2kd[m]  = exp(-2.0*ki[m]*wdt);
        invden[m] = exp(ki[m]*(wdt-bg_h))/(1.0 - exp(-2.0*ki[m]*bg_h));
        
        Aeta[m] = Ai[m];
        Afi[m]  = (bg_si[m]*Ai[m])/ki[m];
        Au[m]   = bg_si[m]*Ai[m]*cosbeta[m];
        Av[m]   = bg_si[m]*Ai[m]*sinbeta[m];
        Aw[m]   = bg_si[m]*Ai[m];
    }
    group_k();
    
    zg.kz = uKmax;
    zg.invalidate();
}

// B 533: mean mass flux of the components, sum g a^2 k / (2 sigma) (sigma of B 530 when it is on)
bool wave_lib_irregular_1st::wave_mass_flux(lexer *p, double &Mx, double &My)
{
    Mx = My = 0.0;
    
    for(int n=0; n<Nw; ++n)
    {
    const double s = (bg_ok && n<(int)bg_si.size() && bg_si[n]>0.0) ? bg_si[n] : wi[n];
    const double M = s>0.0 ? 9.81*Ai[n]*Ai[n]*ki[n]/(2.0*s) : 0.0;
    Mx += M*cosbeta[n];
    My += M*sinbeta[n];
    }
    
    if(B130v==0)
    {
    Mx *= cosgamma;
    My *= singamma;
    }
    
    return true;
}

// the components for the NHFLOW device (wave_irr, nhflow_device_waves.h); not while the components change in time
// (waves on a background, B 530)
bool wave_lib_irregular_1st::wave_irregular(wave_irr &h) const
{
    if(bg_used)
    return false;

    h.M = Nw;
    h.d = wdt;
    h.mu = B130v==0 ? cosgamma : 1.0;
    h.mv = B130v==0 ? singamma : 1.0;
    h.k.assign(ki,ki+Nw);
    h.w.assign(wi,wi+Nw);
    h.e.assign(ei,ei+Nw);
    h.A.assign(Ai,Ai+Nw);
    h.cb.assign(cosbeta,cosbeta+Nw);
    h.sb.assign(sinbeta,sinbeta+Nw);

    return true;
}
