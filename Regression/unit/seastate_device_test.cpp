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

// SEASTATE device (N 60): the kernels of seastate_device_kernels.h on the reference device against
// seastate_source, for the DIA quadruplets (dia: the transfers S and their diagonal derivative L) and the
// conservative DIA of A 769 2 (dia_mp as Phase 29: the loss rates L, N* and the ratios of the second pass, its gains G),
// on full-circle directions and on a compact sector (A 717). Stage 2 (0079): all source terms on the device
// (seastate_device::terms, fill) against seastate_source::compute (Komen and van der Westhuysen, A 769 1 and 2, the
// maximum energy A 737 1, breaking, friction, triads, a wind field, without the DIA); the terms pass below 1e-4. Stage 3
// (0080): the sweeps of the device (cell diagonals) against the serial first-order sweep in double (run_sweep). 0101:
// the source terms of ST4 (A 732 3, 4) on the device against seastate_source::compute, within 1e-3 (the fixed point of u*
// and the wave stress in single precision).
//
// Build:  g++ -O2 -std=c++20 -I../../src seastate_device_test.cpp ../../src/seastate_device.cpp ../../src/seastate_device_metal.cpp ../../src/seastate_source.cpp ../../src/seastate_st4.cpp ../../src/seastate_grid.cpp ../../src/seastate_dispersion.cpp -o seastate_device_test -pthread
// Run:    ./seastate_device_test            (on a Mac also with Metal: ./seastate_device_test metal)
// Passes when every difference is below 2e-5 of the largest value of the cell (single precision against double).

#include"seastate_device.h"
#include"seastate_source.h"
#include"seastate_grid.h"
#include"seastate_dispersion.h"
#include"seastate_store.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<cstring>
#include<memory>
#include<string>
#include<vector>

namespace
{
    const double pi = 3.14159265358979323846;

    struct rng
    {
        unsigned long long s;
        explicit rng(unsigned long long seed) : s(seed) {}
        double operator()()
        {
            s = s*6364136223846793005ULL + 1442695040888963407ULL;
            return double((s>>11) & ((1ULL<<53)-1))/double(1ULL<<53);
        }
    };

    // JONSWAP with cos^2s spreading into the directions of the grid
    void add_system(const seastate_grid &g, float *N, double hs, double tp, double th0, double spr)
    {
        const double fp = 1.0/tp;
        std::vector<double> E(g.nsig), Dm(g.ndir);
        double m0 = 0.0, dsum = 0.0;
        for(int l=0; l<g.nsig; ++l)
        {
            const double f = g.f[l];
            const double sg = f<=fp ? 0.07 : 0.09;
            E[l] = std::pow(f,-5.0)*std::exp(-1.25*std::pow(fp/f,4.0))*std::pow(3.3,std::exp(-0.5*std::pow((f-fp)/(sg*fp),2.0)));
            m0 += E[l]*g.dsig[l]/(2.0*pi);
        }
        for(int m=0; m<g.ndir; ++m)
        {
            const double c = std::cos(0.5*(g.theta[m]-th0));
            Dm[m] = std::pow(c*c,spr);
            dsum += Dm[m]*g.dtheta;
        }
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        N[g.bin(l,m)] += float(hs*hs/16.0/m0*E[l]/(2.0*pi)*Dm[m]/dsum/g.sig[l]);
    }

    // largest difference of a and b over the cell, relative to the largest |b|
    double diff(const float *a, const std::vector<double> &b)
    {
        double m = 0.0, d = 0.0;
        for(size_t n=0; n<b.size(); ++n)
        {
            m = std::max(m,std::fabs(b[n]));
            d = std::max(d,std::fabs(double(a[n])-b[n]));
        }
        return m>0.0 ? d/m : d;
    }

    bool run(const char *label, seastate_grid &g, int type, int ncell)
    {
        const int nbin = g.nbin;
        std::vector<float> N(size_t(ncell)*nbin,0.0f), kc(size_t(ncell)*g.nsig), cg(size_t(ncell)*g.nsig), depth(ncell);
        rng r(4711ULL);
        for(int c=0; c<ncell; ++c)
        {
            const double d = 4.0*std::pow(100.0,r());
            depth[c] = float(d);
            for(int l=0; l<g.nsig; ++l)
            {
                const double k = seastate_wavenumber(g.sig[l],d);
                kc[size_t(c)*g.nsig+l] = float(k);
                cg[size_t(c)*g.nsig+l] = float(seastate_cg(g.sig[l],k,d));
            }
            if(c%17==3)
            continue;                   // a cell without energy
            const double tp = 2.5 + 7.5*r();
            const double th = g.theta[0] + (g.theta[g.ndir-1]-g.theta[0])*r();
            add_system(g,&N[size_t(c)*nbin],std::min(0.2+3.0*r(),0.04*9.81*tp*tp/(2.0*pi)),tp,th,2.0+10.0*r());
            if(c%4==1)
            add_system(g,&N[size_t(c)*nbin],0.3+r(),10.0+5.0*r(),g.theta[0] + (g.theta[g.ndir-1]-g.theta[0])*r(),20.0);
        }

        bool ok = true;
        for(int mp=0; mp<2; ++mp)
        {
            std::string err;
            std::unique_ptr<seastate_device> dv(seastate_device::create(type,2,err));
            if(!dv || !dv->setup(g,ncell,mp==1,err) || !dv->cell_arrays(err))
            {
                std::printf("%-34s %s: %s\n",label,mp ? "A 769 2" : "DIA    ",err.c_str());
                return false;
            }
            std::memcpy(dv->N(),N.data(),N.size()*4);
            std::memcpy(dv->k(),kc.data(),kc.size()*4);
            std::memcpy(dv->depth(),depth.data(),depth.size()*4);
            if(!dv->evaluate(ncell,err))
            {
                std::printf("%-34s evaluate: %s\n",label,err.c_str());
                return false;
            }

            seastate_source_param prm;
            prm.dia = true;
            prm.dia_mp = (mp==1);
            seastate_source src(g,prm);
            std::vector<double> S(nbin), L(nbin), G(nbin), R(nbin), P(nbin), D(nbin);
            double e1 = 0.0, e2 = 0.0, e3 = 0.0;

            if(mp==0)
            for(int c=0; c<ncell; ++c)
            {
                src.quadruplets(&N[size_t(c)*nbin],double(depth[c]),&kc[size_t(c)*g.nsig],S.data(),L.data());
                e1 = std::max(e1,diff(dv->a()+size_t(c)*nbin,S));
                e2 = std::max(e2,diff(dv->b()+size_t(c)*nbin,L));
            }
            else
            {
                // A 769 2 in one call: the gains and loss rates with ratios 1, N* = (A + G)/(B + L), the ratios
                // r = (N/N*_last) N*/N and the gains with them; twice, the second call with N*_last of the first.
                // A = N_old/dt + P and B = 1/dt + D of made-up other source terms; some cells left out (slot -1)
                const double rdt = 1.0/900.0;
                std::vector<double> A(N.size()), B(N.size()), ns(N.size(),-1.0);
                rng q(99ULL);
                for(size_t n=0; n<N.size(); ++n)
                {
                    A[n] = rdt*double(N[n])*(0.5+q()) + 1.0e-3*q()*double(N[n]);
                    B[n] = rdt + 2.0e-3*q();
                    dv->source_a()[n] = float(A[n]);
                    dv->source_b()[n] = float(B[n]);
                    A[n] = double(dv->source_a()[n]);
                    B[n] = double(dv->source_b()[n]);
                }
                for(int c=0; c<ncell; ++c)
                dv->slot()[c] = (c%17==3 || c%7==2) ? -1 : ncell-1-c;      // the slots in another order

                for(int call=0; call<2; ++call)
                {
                    // (the evaluate() above ran before A, B and the slots were set: all cells left out)
                    if(!dv->evaluate(ncell,err))
                    return false;

                    for(int c=0; c<ncell; ++c)
                    {
                        const float *Nc = &N[size_t(c)*nbin];
                        const int sl = dv->slot()[c];
                        src.compute(Nc,double(depth[c]),&kc[size_t(c)*g.nsig],&cg[size_t(c)*g.nsig],P.data(),D.data());
                        std::fill(R.begin(),R.end(),1.0);
                        src.dia_mp(Nc,R.data(),G.data(),L.data());
                        if(!(src.Etot>0.0))
                        {
                            std::fill(G.begin(),G.end(),0.0);
                            std::fill(L.begin(),L.end(),0.0);
                        }
                        e2 = std::max(e2,diff(dv->b()+size_t(c)*nbin,L));

                        if(sl>=0)
                        {
                            std::vector<double> st(nbin);
                            for(int b=0; b<nbin; ++b)
                            {
                                const size_t x = size_t(c)*nbin+b, xs = size_t(sl)*nbin+b;
                                const double den = B[x] + L[b];
                                const double nstar = den>0.0 ? (A[x] + G[b])/den : double(Nc[b]);
                                if(Nc[b]>0.0f)
                                {
                                    const double cf = ns[xs]>0.0 ? std::min(std::max(double(Nc[b])/ns[xs],0.25),4.0) : 1.0;
                                    R[b] = cf*nstar/double(Nc[b]);
                                }
                                ns[xs] = nstar;
                                st[b] = nstar;
                            }
                            e3 = std::max(e3,diff(dv->state()+size_t(sl)*nbin,st));
                            src.dia_mp(Nc,R.data(),G.data(),L.data(),true);
                            if(!(src.Etot>0.0))
                            std::fill(G.begin(),G.end(),0.0);
                        }

                        e1 = std::max(e1,diff(dv->a()+size_t(c)*nbin,G));
                    }
                }
            }

            const bool pass = e1<2.0e-5 && e2<2.0e-5 && e3<2.0e-5;
            ok = ok && pass;
            if(mp==0)
            std::printf("%-34s DIA      S %.1e  L %.1e                 %s\n",label,e1,e2,pass ? "ok" : "FAIL");
            else
            std::printf("%-34s A 769 2  G %.1e  L %.1e  N* %.1e          %s\n",label,e1,e2,e3,pass ? "ok" : "FAIL");
        }
        return ok;
    }
}

namespace
{
    // stage 2: all source terms on the device (seastate_device::terms, fill) against seastate_source::compute, the
    // kept P and D of every bin of every cell, the slots of the kept terms in another order than the cells
    bool run_terms(const char *label, seastate_grid &g, int type, int ncell, seastate_source_param prm, bool field)
    {
        const int nbin = g.nbin, nsig = g.nsig;
        const bool mp = prm.dia_mp;
        std::vector<float> N(size_t(ncell)*nbin,0.0f), N0(N.size()), kc(size_t(ncell)*nsig), cg(size_t(ncell)*nsig), depth(ncell);
        std::vector<double> U10(ncell), wd(ncell);
        rng r(1234ULL);
        for(int c=0; c<ncell; ++c)
        {
            const double d = (c%9==5) ? 1.5 : 2.0*std::pow(150.0,r());       // some shallow cells: triads, maximum energy
            depth[c] = float(d);
            for(int l=0; l<nsig; ++l)
            {
                const double k = seastate_wavenumber(g.sig[l],d);
                kc[size_t(c)*nsig+l] = float(k);
                cg[size_t(c)*nsig+l] = float(seastate_cg(g.sig[l],k,d));
            }
            U10[c] = field ? 25.0*r() : prm.U10;
            wd[c] = field ? 2.0*pi*r() : prm.wdir;
            if(field && prm.st4 && c%11==7)
            U10[c] = 0.0;                       // 0101: a calm cell (the whitecapping of ST4 alone)
            if(c%17==3)
            continue;
            const double tp = 2.5 + 7.5*r();
            const double th = g.theta[0] + (g.theta[g.ndir-1]-g.theta[0])*r();
            add_system(g,&N[size_t(c)*nbin],std::min(0.2+3.0*r(),0.04*9.81*tp*tp/(2.0*pi)),tp,th,2.0+10.0*r());
            if(c%4==1)
            add_system(g,&N[size_t(c)*nbin],0.3+r(),10.0+5.0*r(),g.theta[0] + (g.theta[g.ndir-1]-g.theta[0])*r(),20.0);
        }
        for(size_t n=0; n<N.size(); ++n)
        N0[n] = float(double(N[n])*(0.7+0.5*r()));

        std::string err;
        std::unique_ptr<seastate_device> dv(seastate_device::create(type,2,err));
        std::vector<int> col(2*g.ndir);
        for(int m=0; m<g.ndir; ++m)
        {
        col[m] = m;                 // one block of all directions: P of frequency l at l*ndir + m, D at (nsig+l)*ndir + m
        col[g.ndir+m] = g.ndir;
        }
        if(!dv || !dv->setup(g,ncell,mp,err) || !dv->terms(g,prm,g.ndir,col.data(),err) || !dv->cell_arrays(err))
        {
            std::printf("%-44s %s\n",label,err.c_str());
            return false;
        }

        seastate_source src(g,prm);
        const double rdt = 1.0/900.0;
        std::memcpy(dv->N(),N.data(),N.size()*4);
        std::memcpy(dv->k(),kc.data(),kc.size()*4);
        std::memcpy(dv->depth(),depth.data(),depth.size()*4);
        std::memcpy(dv->cg(),cg.data(),cg.size()*4);
        if(mp)
        std::memcpy(dv->n0(),N0.data(),N0.size()*4);
        // 0101 (ST4): with the wind field every third cell from the state of a last time step (A 768 1)
        auto lagged = [&](int c) {return prm.st4 && field && c%3==0;};
        auto lagtw = [&](int c) {return 0.002*U10[c]*U10[c]*(0.3+0.4*double(c%5)/4.0);};
        // 0109 (ST4): every third cell with the fixed point from a root of before (seastate_st4::warm, q4[3], q4[4]),
        // below and above the root of the cell; the others from 0
        auto warmed = [&](int c) {return prm.st4 && c%3==1;};
        for(int c=0; c<ncell; ++c)
        {
            dv->wind()[3*c] = (prm.wind && U10[c]>0.0 && !prm.st4) ? float(src.ustar_of(U10[c])) : 0.0f;
            dv->wind()[3*c+1] = float(std::cos(wd[c]));
            dv->wind()[3*c+2] = float(std::sin(wd[c]));
            dv->cslot()[c] = ncell-1-c;
            if(prm.st4)
            {
                float *q4 = dv->st4() + 16*c;
                q4[0] = float(U10[c]);
                q4[1] = float(wd[c]);
                q4[2] = lagged(c) ? 1.0f : 0.0f;
                q4[3] = (lagged(c) || warmed(c)) ? float(lagtw(c)) : 0.0f;
                q4[4] = (lagged(c) || warmed(c)) ? float(wd[c]+0.1) : 0.0f;
                q4[5] = float(0.04*U10[c]);
            }
        }
        if(!dv->fill(ncell,float(rdt),err))
        {
            std::printf("%-44s fill: %s\n",label,err.c_str());
            return false;
        }

        std::vector<double> P(nbin), D(nbin), G(nbin), G2(nbin), L(nbin), R(nbin);
        double ep = 0.0, ed = 0.0, ee = 0.0, es = 0.0;
        int bad = 0, capped = 0, tri = 0, tails = 0;
        const float *cp = dv->cell_par();
        for(int c=0; c<ncell; ++c)
        {
            const float *Nc = &N[size_t(c)*nbin];
            const double d = double(depth[c]);
            const int fl = int(cp[16*c+1]);
            if(src.cap_needed(Nc,d))
            {
                src.drop_rows();
                ++capped;
                if((fl&1)!=0) ++bad;
                continue;
            }
            src.drop_rows();
            src.set_wind(U10[c],wd[c]);
            if(lagged(c))
            src.lag(lagtw(c),wd[c]+double(float(0.1)),double(float(0.04*U10[c])));
            if(warmed(c))
            src.warm(double(float(lagtw(c))),double(float(wd[c]+0.1)));
            src.compute(Nc,d,&kc[size_t(c)*nsig],&cg[size_t(c)*nsig],P.data(),D.data());
            // 0101: u*, the wave stress and the first frequency of the tail of ST4
            if(prm.st4)
            {
                const float *q4 = dv->st4() + 16*c;
                const seastate_st4 &w = src.st4();
                const bool calm = !(U10[c]>0.0);
                es = std::max(es,std::fabs(double(q4[8])-(calm ? 0.0 : w.ust))/std::max(w.ust,1.0e-3));
                es = std::max(es,std::fabs(double(q4[10])-(calm ? 0.0 : w.tauw))/std::max(w.tauw,1.0e-4));
                if(int(q4[14])!=src.tail_from())
                ++tails;
            }

            if(mp && src.Etot>0.0)
            {
                const float *No = &N0[size_t(c)*nbin];
                std::fill(R.begin(),R.end(),1.0);
                src.dia_mp(Nc,R.data(),G.data(),L.data());
                for(int b=0; b<nbin; ++b)
                {
                    const double den = rdt + D[b] + L[b];
                    const double nstar = den>0.0 ? (rdt*double(No[b]) + P[b] + G[b])/den : double(Nc[b]);
                    if(Nc[b]>0.0f)
                    R[b] = nstar/double(Nc[b]);
                }
                src.dia_mp(Nc,R.data(),G2.data(),L.data(),true);
                for(int b=0; b<nbin; ++b)
                {
                    P[b] += G2[b];
                    D[b] += L[b];
                }
            }

            const float *kp = dv->kept() + size_t(ncell-1-c)*2*nsig*g.ndir;
            ep = std::max(ep,diff(kp,P));
            ed = std::max(ed,diff(kp+size_t(nsig)*g.ndir,D));
            ee = std::max(ee,std::fabs(double(cp[16*c])-src.Etot)/std::max(src.Etot,1.0e-30));
            if((fl&1)==0 || ((fl&2)!=0)!=src.triads_active())
            ++bad;
            if(src.triads_active())
            ++tri;
            if(prm.limiter_type==1 && std::fabs(double(cp[16*c+2])-src.hj_scale())>(prm.st4 ? 1.0e-3 : 1.0e-5)*std::max(src.hj_scale(),1.0e-30))
            ++bad;
        }

        // ST4 (0101): the fixed point of u* and tau_w in single precision
        const double tol = prm.st4 ? 1.0e-3 : 1.0e-4;
        const bool pass = ep<tol && ed<tol && ee<1.0e-5 && bad==0 && es<tol && tails==0;
        std::printf("%-46s P %.1e  D %.1e  E %.1e  capped %2d  triads %2d  wrong flags %d  %s\n",label,ep,ed,ee,capped,tri,bad,
                    pass ? "ok" : "FAIL");
        if(prm.st4)
        std::printf("%-46s u*, tau_w %.1e  other tails %d\n","",es,tails);
        return pass;
    }

    bool terms_all(const char *label, seastate_grid &g, int type, int ncell)
    {
        bool ok = true;
        std::string head = label;
        seastate_source_param a;               // Komen, DIA, SWAN limiter, Battjes-Janssen, friction, triads
        a.wind = true; a.U10 = 15.0; a.wdir = 0.4; a.komen = true; a.dia = true;
        a.breaking = true; a.friction = true; a.triads = true;
        ok = run_terms((head+": Komen, DIA, B-J, fr, LTA").c_str(),g,type,ncell,a,false) && ok;

        seastate_source_param b = a;            // van der Westhuysen, A 769 2, maximum energy, wind field
        b.westh = true; b.dia_mp = true; b.wc_newton = true; b.flmax = 0.031; b.limiter = 0.0; b.emax = true;
        ok = run_terms((head+": Westh, A 769 2, A 737 1, field").c_str(),g,type,ncell,b,true) && ok;

        seastate_source_param c = a;            // van der Westhuysen without DIA, linear growth
        c.westh = true; c.dia = false; c.wc_newton = true; c.brk_newton = true;      // 0103: linearised (A 767 1)
        ok = run_terms((head+": Westh, no DIA, linear growth").c_str(),g,type,ncell,c,true) && ok;

        seastate_source_param e = a;            // Komen, A 769 1, Roelvink, Komen linearised
        e.limiter_type = 1; e.limiter_dt = 600.0; e.breaking_model = 2; e.wc_newton = true; e.triads = false;
        ok = run_terms((head+": Komen, A 769 1, Roelvink").c_str(),g,type,ncell,e,false) && ok;

        // 0101: Ardhuin et al. (A 732 3) with the DIA, A 769 1, a wind field with calm cells and the state of a last time
        // step; Janssen and Bidlot (A 732 4) without the DIA
        seastate_source_param f = a;
        f.st4 = true; f.limiter_type = 1; f.limiter_dt = 600.0; f.triads = false;
        ok = run_terms((head+": ST4, DIA, A 769 1, field, lag").c_str(),g,type,ncell,f,true) && ok;
        seastate_source_param h = a;
        h.st4 = true; h.st4p = seastate_st4_param::jb2023(); h.dia = false; h.breaking = false;
        ok = run_terms((head+": JB 2023, no DIA").c_str(),g,type,ncell,h,false) && ok;
        return ok;
    }

    // stage 3 (0080): the sweeps on the device (seastate_device::sweep, cell diagonals) against the serial sweep of the
    // first-order cell solve in double precision, written out here as seastate_implicit::cell does it: an nx x ny grid
    // with dry cells, a boundary spectrum on the west side, a zero-gradient east side (A 711 2), the cells of the pools in another order than the slots,
    // the kept terms, refraction, the limiter (lim 1 SWAN, 2 Hersbach-Janssen), the FLMAX bound, settled cells, and the
    // change and the energy of the solved cells (A 782), the change of E_tot (A 737 1). The spectra of the pools are compared after the four sweeps.
    bool run_sweep(const char *label, seastate_grid &g, int type, int nx, int ny, int lim, bool nupb, bool refr)
    {
        const int nbin = g.nbin, nsig = g.nsig, nd = g.ndir;
        rng r(97ULL + 13ULL*nx + 7ULL*lim);

        // the wet cells, their slots, their place in the pools (reversed)
        std::vector<int> slot(size_t(nx)*ny,-1), si, sj;
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        if(!((i*7+j*3)%11==4 && i>0))
        {
            slot[size_t(i)*ny+j] = int(si.size());
            si.push_back(i);
            sj.push_back(j);
        }
        const int ns = int(si.size());
        // the pools as seastate_store keeps them (from mmap: page-aligned, the Metal GPU takes them as they are)
        std::vector<float,seastate_calloc_allocator<float>> pool(size_t(ns+3)*nbin), pool0(size_t(ns+3)*nbin);
        std::vector<int> off(ns), off0(ns);
        for(int s=0; s<ns; ++s)
        {
            off[s] = (ns-1-s+2)*nbin;
            off0[s] = (s+1)*nbin;
        }

        std::vector<float> depth(ns), kc(size_t(ns)*nsig), cg(size_t(ns)*nsig), ar(size_t(ns)*nsig), dd(4*size_t(ns)), hj(ns);
        std::vector<int> need(ns), nb(4*size_t(ns));
        const double dx = 500.0, dy = 400.0;
        for(int s=0; s<ns; ++s)
        {
            const double d = 3.0 + 60.0*r();
            depth[s] = float(d);
            const bool kin = (s%13)!=5;
            for(int l=0; l<nsig; ++l)
            {
                const double k = seastate_wavenumber(g.sig[l],d);
                kc[size_t(s)*nsig+l] = float(k);
                cg[size_t(s)*nsig+l] = float(seastate_cg(g.sig[l],k,d));
                ar[size_t(s)*nsig+l] = (refr && kin) ? float(seastate_refraction(g.sig[l],k,d)) : 0.0f;
            }
            dd[4*s] = float(0.02*(r()-0.5));
            dd[4*s+1] = float(0.02*(r()-0.5));
            dd[4*s+2] = float(1.0/dx);
            dd[4*s+3] = float(1.0/dy);
            hj[s] = (s%9==2) ? 0.0f : float(0.05*r());
            need[s] = (s%10==7) ? 0 : 1;
            float *Nc = &pool[size_t(off[s])], *N0c = &pool0[size_t(off0[s])];
            add_system(g,Nc,0.5+2.0*r(),4.0+6.0*r(),2.0*pi*r(),3.0+6.0*r());
            for(int b=0; b<nbin; ++b)
            N0c[b] = float(double(Nc[b])*(0.6+0.6*r()));
        }

        // the boundary spectra: one per row of the west side
        std::vector<float> B(size_t(ny)*nbin,0.0f);
        for(int j=0; j<ny; ++j)
        add_system(g,&B[size_t(j)*nbin],1.5,8.0,0.2,8.0);

        auto code = [&](int i, int j) -> int
        {
            if(i<0)
            return (j>=0 && j<ny) ? -3-j : -1;
            if(i>=nx)
            return -2;
            if(j<0 || j>=ny)
            return -1;
            return slot[size_t(i)*ny+j];
        };
        for(int s=0; s<ns; ++s)
        {
            nb[4*s] = code(si[s]-1,sj[s]);
            nb[4*s+1] = code(si[s]+1,sj[s]);
            nb[4*s+2] = code(si[s],sj[s]-1);
            nb[4*s+3] = code(si[s],sj[s]+1);
        }

        // the tables, FLMAX, the quadrants, the diagonals
        std::vector<float> tab(size_t(11)*nd + 3*size_t(nsig));
        for(int m=0; m<nd; ++m)
        {
            tab[m] = float(g.costh[m]); tab[nd+m] = float(g.sinth[m]);
            tab[2*nd+m] = float(g.costhf[m]); tab[3*nd+m] = float(g.sinthf[m]);
            tab[4*nd+m] = float(g.costhl[m]); tab[5*nd+m] = float(g.sinthl[m]);
            tab[6*nd+m] = float((1.0/g.dtheta)/g.wth[m]); tab[7*nd+m] = float(g.wth[m]);
        }
        std::vector<double> we(nsig);
        for(int l=0; l<nsig; ++l)
        {
            we[l] = g.sig[l]*g.dtheta*(g.dsig[l] + (l==nsig-1 ? 0.37 : 0.0));
            tab[8*nd+l] = float(g.sig[l]);
            tab[8*nd+nsig+l] = float(g.dsig[l]);
            tab[8*nd+2*nsig+l] = float(we[l]);
        }
        std::vector<float> nup;
        if(nupb)
        for(int l=0; l<nsig; ++l)
        nup.push_back(float(0.0081/(2.0*std::pow(g.sig[l],5.0)/(9.81*9.81))*0.3/g.sig[l]));

        int m0[4], m1[4];
        for(int q=0; q<4; ++q) {m0[q] = nd; m1[q] = -1;}
        for(int m=0; m<nd; ++m) {m0[g.quad[m]] = std::min(m0[g.quad[m]],m); m1[g.quad[m]] = std::max(m1[g.quad[m]],m);}

        // the quadrant blocks of the spectra of the sweeps (0093): the block of quadrant q at m0[q]*nsig (col0 = ma)
        for(int m=0; m<nd; ++m)
        {
            const int q = g.quad[m];
            tab[8*nd+3*nsig+m] = float(m0[q]*nsig + m-m0[q]);
            tab[9*nd+3*nsig+m] = float(m1[q]-m0[q]+1);
            tab[10*nd+3*nsig+m] = float(q);         // 0106: the quadrant of the direction (the sums of the rows)
        }

        std::vector<int> diag[4], start[4];
        for(int q=0; q<4; ++q)
        {
            const bool idown = (q==1 || q==2), jdown = (q==2 || q==3);
            std::vector<std::vector<int>> dl(size_t(nx+ny-1));
            for(int s=0; s<ns; ++s)
            dl[size_t((idown ? nx-1-si[s] : si[s]) + (jdown ? ny-1-sj[s] : sj[s]))].push_back(s);
            for(auto &x : dl)
            if(!x.empty())
            {
                start[q].push_back(int(diag[q].size()));
                diag[q].insert(diag[q].end(),x.begin(),x.end());
            }
            start[q].push_back(int(diag[q].size()));
        }

        // the device
        seastate_source_param prm;
        prm.wind = true; prm.komen = true; prm.dia = false;
        std::string err;
        std::unique_ptr<seastate_device> dv(seastate_device::create(type,2,err));
        std::vector<int> col(2*nd);
        for(int m=0; m<nd; ++m)
        {
        col[m] = m;
        col[nd+m] = nd;
        }
        if(!dv || !dv->setup(g,ns,false,err) || !dv->terms(g,prm,nd,col.data(),err)
           || !dv->sweep_init(ns,nd,tab,nup,diag,start,err) || !dv->sweep_pools(pool.data(),pool.size(),pool0.data(),pool0.size(),err))
        {
            std::printf("%-46s %s\n",label,err.c_str());
            return false;
        }

        const double rdt = 1.0/600.0, limiter = 0.1, limdt = 600.0;
        float *kept = dv->kept();
        for(int s=0; s<ns; ++s)
        {
            const float *Nc = &pool[size_t(off[s])];
            for(int l=0; l<nsig; ++l)
            for(int m=0; m<nd; ++m)
            {
                // the block of the quadrant of m (as the sweeps read it: col0 = ma, nq directions)
                const int q = g.quad[m], ma = m0[q], nq = m1[q]-m0[q]+1;
                float *kq = kept + size_t(s)*2*nsig*nd + size_t(ma)*2*nsig;
                kq[size_t(l)*nq + m-ma] = float(rdt*double(Nc[g.bin(l,m)])*0.3*r());
                kq[size_t(nsig + l)*nq + m-ma] = float(rdt*0.5*r());
            }
        }
        std::copy(off.begin(),off.end(),dv->sw_off());
        std::copy(off0.begin(),off0.end(),dv->sw_off0());
        std::copy(nb.begin(),nb.end(),dv->sw_nb());
        std::copy(cg.begin(),cg.end(),dv->sw_cg());
        std::copy(kc.begin(),kc.end(),dv->sw_k());
        std::copy(ar.begin(),ar.end(),dv->sw_ar());
        std::copy(dd.begin(),dd.end(),dv->sw_dd());
        std::copy(hj.begin(),hj.end(),dv->sw_hj());
        std::copy(need.begin(),need.end(),dv->sw_need());
        float *Bd = dv->sw_bnd(ny);
        std::copy(B.begin(),B.end(),Bd);
        // the spectra and N_old into the quadrant blocks of the sweeps (0093); back after the sweeps
        if(!dv->sweep_load(true,err))
        {
            std::printf("%-46s sweep_load: %s\n",label,err.c_str());
            return false;
        }

        // the reference: the same spectra, swept serially in double
        std::vector<float> ref(pool.begin(),pool.end());
        std::vector<double> dEr(ns,0.0), Ear(4*size_t(ns),0.0), dEd(ns,0.0), Ead(4*size_t(ns),0.0), Etr(ns,0.0), Etd(ns,0.0);
        std::vector<double> di(nd), rh(nd), la(nd), up(nd), cp(nd), dp(nd), so(nd);
        double eN = 0.0, eA = 0.0, eS = 0.0, eR = 0.0;

        for(int q=0; q<4; ++q)
        {
            if(m1[q]<m0[q])
            continue;
            const int ma = m0[q], nq = m1[q]-m0[q]+1;
            const int mlo = g.prev(ma), mhi = g.next(ma+nq-1);
            const bool idown = (q==1 || q==2), jdown = (q==2 || q==3);

            for(int ii=0; ii<nx; ++ii)
            for(int jj=0; jj<ny; ++jj)
            {
                const int i = idown ? nx-1-ii : ii, j = jdown ? ny-1-jj : jj;
                const int s = slot[size_t(i)*ny+j];
                if(s<0 || need[s]==0)
                continue;
                float *N = &ref[size_t(off[s])];
                const float *N0 = &pool0[size_t(off0[s])];
                const float *nbN[4];
                const float *nbc[4];
                for(int f=0; f<4; ++f)
                {
                    const int c = nb[4*s+f];
                    nbN[f] = c>=0 ? &ref[size_t(off[c])] : (c<=-3 ? &B[size_t(-3-c)*nbin] : nullptr);
                    nbc[f] = c>=0 ? &cg[size_t(c)*nsig] : nullptr;
                }
                double dsum = 0.0, esum = 0.0, etsum = 0.0;
                for(int l=0; l<nsig; ++l)
                {
                    const double cgl = cg[size_t(s)*nsig+l];
                    const double cgW = nbc[0] ? 0.5*(cgl+nbc[0][l]) : cgl, cgE = nbc[1] ? 0.5*(cgl+nbc[1][l]) : cgl;
                    const double cgS = nbc[2] ? 0.5*(cgl+nbc[2][l]) : cgl, cgN = nbc[3] ? 0.5*(cgl+nbc[3][l]) : cgl;
                    const double A = refr ? double(ar[size_t(s)*nsig+l]) : 0.0;
                    const double ddx = dd[4*s], ddy = dd[4*s+1];
                    auto pos = [](double a) {return a>0.0 ? a : 0.0;};
                    auto neg = [](double a) {return a<0.0 ? a : 0.0;};
                    const float *kp = kept + size_t(s)*2*nsig*nd + size_t(ma)*2*nsig + size_t(l)*nq;
                    const float *kd = kp + size_t(nsig)*nq;
                    double ctm0 = 0.0, ctp1 = 0.0;
                    for(int n=0; n<nq; ++n)
                    {
                        const int m = ma+n, b = g.bin(l,m);
                        const double cs = g.costh[m], sn = g.sinth[m];
                        const double ctp = A*(g.sinthf[m]*ddx - g.costhf[m]*ddy), ctm = A*(g.sinthl[m]*ddx - g.costhl[m]*ddy);
                        const double rth = (1.0/g.dtheta)/g.wth[m];
                        const double cxw = cgW*cs, cxe = cgE*cs, cys = cgS*sn, cyn = cgN*sn;
                        di[n] = rdt + (pos(cxe)-neg(cxw))/dx + (pos(cyn)-neg(cys))/dy + double(kd[n]) + (pos(ctp)-neg(ctm))*rth;
                        rh[n] = rdt*double(N0[b]) + double(kp[n])
                              + (nbN[0] ? pos(cxw)/dx*double(nbN[0][b]) : 0.0) - (nbN[1] ? neg(cxe)/dx*double(nbN[1][b]) : 0.0)
                              + (nbN[2] ? pos(cys)/dy*double(nbN[2][b]) : 0.0) - (nbN[3] ? neg(cyn)/dy*double(nbN[3][b]) : 0.0);
                        la[n] = -pos(ctm)*rth;
                        up[n] = neg(ctp)*rth;
                        // a zero-gradient side (the east side here)
                        double aself = 0.0;
                        if(nb[4*s]==-2) aself += pos(cxw)/dx;
                        if(nb[4*s+1]==-2) aself -= neg(cxe)/dx;
                        if(nb[4*s+2]==-2) aself += pos(cys)/dy;
                        if(nb[4*s+3]==-2) aself -= neg(cyn)/dy;
                        if(aself>0.0)
                        {
                            const double dg = di[n] - (pos(ctp)-neg(ctm))*rth;
                            if(dg-aself>=0.5*dg)
                            di[n] -= aself;
                            else
                            rh[n] += aself*double(N[b]);
                        }
                        if(n==0) ctm0 = ctm;
                        if(n==nq-1) ctp1 = ctp;
                    }
                    if(mlo>=0)
                    rh[0] += pos(ctm0)*(1.0/g.dtheta)/g.wth[ma]*double(N[g.bin(l,mlo)]);
                    if(mhi>=0)
                    rh[nq-1] -= neg(ctp1)*(1.0/g.dtheta)/g.wth[ma+nq-1]*double(N[g.bin(l,mhi)]);
                    la[0] = 0.0;
                    up[nq-1] = 0.0;

                    bool ok = true;
                    for(int n=0; n<nq; ++n)
                    {
                        const double den = di[n] - (n>0 ? la[n]*cp[n-1] : 0.0);
                        if(!(den>1.0e-300)) {ok = false; cp[n] = dp[n] = 0.0; continue;}
                        cp[n] = up[n]/den;
                        dp[n] = (rh[n] - (n>0 ? la[n]*dp[n-1] : 0.0))/den;
                    }
                    for(int n=nq-1; n>=0; --n)
                    so[n] = (n<nq-1) ? dp[n] - cp[n]*so[n+1] : dp[n];

                    double dmax = -1.0;
                    const double sg = g.sig[l], kl = std::max(double(kc[size_t(s)*nsig+l]),1.0e-12);
                    if(lim==1)
                    dmax = limiter*0.0081/(2.0*sg*kl*kl*kl*std::max(cgl,1.0e-12));
                    else if(lim==2 && hj[s]>0.0f)
                    {
                        const double f = sg/(2.0*pi);
                        dmax = 5.0e-7*9.81/(f*f*f*f)*double(hj[s])*limdt/(2.0*pi*sg);
                    }
                    double a = 0.0, e = 0.0, de = 0.0;
                    for(int n=0; n<nq; ++n)
                    {
                        const int b = g.bin(l,ma+n);
                        const double o = N[b];
                        double v = so[n];
                        if(dmax>=0.0)
                        v = std::min(std::max(v,o-dmax),o+dmax);
                        if(nupb)
                        v = std::min(v,double(nup[l]));
                        if(!ok)
                        v = 0.0;
                        N[b] = float(v);
                        a += std::fabs(double(N[b])-o)*g.wth[ma+n];
                        e += double(N[b])*g.wth[ma+n];
                        de += (double(N[b])-o)*g.wth[ma+n];
                    }
                    dsum += a*g.sig[l]*g.dsig[l];
                    esum += e*g.sig[l]*g.dsig[l];
                    etsum += de*we[l];
                }
                dEr[s] += dsum;
                Ear[4*size_t(s)+q] = esum;
                Etr[s] += etsum;
            }

            seastate_sweep_par P;
            P.q = q; P.ma = ma; P.nq = nq; P.mlo = mlo; P.mhi = mhi; P.col0 = ma; P.refr = refr ? 1 : 0; P.lim = lim;
            P.hasnup = nupb ? 1 : 0; P.act = 1; P.rdt = float(rdt); P.limiter = float(limiter); P.limdt = float(limdt);
            // in two command buffers where the test splits (as around a cell the CPU solves)
            const int split = (lim==2) ? int(start[q].size())/3 : -1;
            if(!dv->sweep(P,0,split,err) || (split>=0 && !dv->sweep(P,split,-1,err)))
            {
                std::printf("%-46s sweep: %s\n",label,err.c_str());
                return false;
            }
            // 0106: act summed over the frequencies per slot by the device (sw_asum), against the sums of act here
            const float *act = dv->sw_act(), *as = dv->sw_asum();
            for(int s=0; s<ns; ++s)
            if(need[s]!=0)
            {
                double a = 0.0, e = 0.0, de = 0.0, aa = 0.0;
                for(int l=0; l<nsig; ++l)
                {
                    a += act[(size_t(s)*nsig+l)*3];
                    e += act[(size_t(s)*nsig+l)*3+1];
                    de += act[(size_t(s)*nsig+l)*3+2];
                    aa += std::fabs(double(act[(size_t(s)*nsig+l)*3+2]));
                }
                eS = std::max(eS,std::fabs(a-double(as[3*size_t(s)]))/std::max(e,1.0e-30));
                eS = std::max(eS,std::fabs(e-double(as[3*size_t(s)+1]))/std::max(e,1.0e-30));
                eS = std::max(eS,std::fabs(de-double(as[3*size_t(s)+2]))/std::max(aa,1.0e-30));
                dEd[s] += double(as[3*size_t(s)]);
                Ead[4*size_t(s)+q] = double(as[3*size_t(s)+1]);
                Etd[s] += double(as[3*size_t(s)+2]);
            }
        }

        if(!dv->sweep_store(err))
        {
            std::printf("%-46s sweep_store: %s\n",label,err.c_str());
            return false;
        }

        // 0106: the sums of the rows per quadrant the device keeps (sw_rs) against the spectra after the sweeps
        {
            const float *rs = dv->sw_rs();
            for(int s=0; s<ns; ++s)
            for(int l=0; l<nsig; ++l)
            {
                double sq[4] = {0.0,0.0,0.0,0.0}, tot = 0.0;
                for(int m=0; m<nd; ++m)
                {
                    sq[g.quad[m]] += double(pool[size_t(off[s]) + size_t(g.bin(l,m))]);
                    tot += std::fabs(double(pool[size_t(off[s]) + size_t(g.bin(l,m))]));
                }
                for(int q=0; q<4; ++q)
                eR = std::max(eR,std::fabs(sq[q]-double(rs[(size_t(s)*nsig+l)*4+q]))/std::max(tot,1.0e-30));
            }
        }

        // the spectra of all cells (relative to the largest value of the cell), the energies of the quadrants, and the
        // change summed over the sweeps (relative to the energy of the cell)
        int nsolved = 0;
        for(int s=0; s<ns; ++s)
        {
            const float *a = &pool[size_t(off[s])], *b = &ref[size_t(off[s])];
            double m = 0.0, d = 0.0, et = 0.0;
            for(int x=0; x<nbin; ++x)
            {
                m = std::max(m,std::fabs(double(b[x])));
                d = std::max(d,std::fabs(double(a[x])-double(b[x])));
            }
            eN = std::max(eN,m>0.0 ? d/m : d);
            if(need[s]==0)
            continue;
            ++nsolved;
            for(int q=0; q<4; ++q)
            {
                et += Ear[4*size_t(s)+q];
                eA = std::max(eA,std::fabs(Ead[4*size_t(s)+q]-Ear[4*size_t(s)+q])/std::max(Ear[4*size_t(s)+q],1.0e-30));
            }
            eA = std::max(eA,std::fabs(dEd[s]-dEr[s])/std::max(et,1.0e-30));
            eA = std::max(eA,std::fabs(Etd[s]-Etr[s])/std::max(et,1.0e-30));
        }

        const bool pass = eN<2.0e-5 && eA<2.0e-5 && eS<2.0e-5 && eR<2.0e-5;
        std::printf("%-46s N %.1e  A 782, E_tot %.1e  sums of act %.1e, of the rows %.1e  %d of %d cells solved, %d diagonals  %s\n",
                    label,eN,eA,eS,eR,nsolved,ns,int(start[0].size())-1,pass ? "ok" : "FAIL");
        return pass;
    }
}

int main(int argc, char **argv)
{
    const int type = (argc>1 && std::string(argv[1])=="metal") ? 1 : 2;
    bool ok = true;
    std::setvbuf(stdout,nullptr,_IOLBF,0);      // 0109: the lines up to a crash are kept when the output goes to a file

    {
        seastate_grid g(32,0.04,1.0,36);
        ok = run("32 x 36, full circle",g,type,64) && ok;
    }
    {
        seastate_grid g(25,0.05,0.8,24);
        ok = run("25 x 24, full circle",g,type,40) && ok;
    }
    {
        seastate_grid g(31,0.05,1.0,72);
        g.compact_sector(pi,2.0*pi);
        std::printf("compact sector 180 .. 360 deg: %d directions, periodic %d\n",g.ndir,int(g.periodic));
        ok = run("31 x 72, compact sector 180-360",g,type,64) && ok;
    }
    {
        seastate_grid g(32,0.04,1.0,36);
        g.compact_sector(0.25*pi,0.75*pi);
        std::printf("compact sector 45 .. 135 deg: %d directions, periodic %d\n",g.ndir,int(g.periodic));
        ok = run("32 x 36, compact sector 45-135",g,type,40) && ok;
    }

    // stage 2: all source terms
    {
        seastate_grid g(32,0.04,1.0,36);
        ok = terms_all("32 x 36",g,type,64) && ok;
    }
    {
        seastate_grid g(31,0.05,1.0,72);
        g.compact_sector(pi,2.0*pi);
        ok = terms_all("31 x 72 sector",g,type,48) && ok;
    }

    // stage 3: the sweeps
    {
        seastate_grid g(32,0.04,1.0,36);
        ok = run_sweep("sweeps 32 x 36, 23 x 17, SWAN limiter",g,type,23,17,1,false,true) && ok;
        ok = run_sweep("sweeps 32 x 36, 23 x 17, HJ limiter, FLMAX",g,type,23,17,2,true,true) && ok;
        ok = run_sweep("sweeps 32 x 36, 23 x 17, no limiter, no refr.",g,type,23,17,0,false,false) && ok;
    }
    {
        seastate_grid g(25,0.05,0.8,72);
        g.compact_sector(pi,2.0*pi);
        ok = run_sweep("sweeps 25 x 72 sector, 30 x 11",g,type,30,11,1,true,true) && ok;
    }

    std::printf("%s\n",ok ? "seastate_device_test PASSED" : "seastate_device_test FAILED");
    return ok ? 0 : 1;
}
