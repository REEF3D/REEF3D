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

// SEASTATE device (A 759): the kernels of seastate_device_kernels.h on the reference device against
// seastate_source, for the DIA quadruplets (dia: the transfers S and their diagonal derivative L) and the
// conservative DIA of A 769 2 (dia_mp as Phase 29: the loss rates L, N* and the ratios of the second pass, its gains G),
// on full-circle directions and on a compact sector (A 717).
//
// Build:  g++ -O2 -std=c++20 -I../../src seastate_device_test.cpp ../../src/seastate_device.cpp ../../src/seastate_device_metal.cpp ../../src/seastate_source.cpp ../../src/seastate_st4.cpp ../../src/seastate_grid.cpp ../../src/seastate_dispersion.cpp -o seastate_device_test -pthread
// Run:    ./seastate_device_test            (on a Mac also with Metal: ./seastate_device_test metal)
// Passes when every difference is below 2e-5 of the largest value of the cell (single precision against double).

#include"seastate_device.h"
#include"seastate_source.h"
#include"seastate_grid.h"
#include"seastate_dispersion.h"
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
            if(!dv || !dv->setup(g,ncell,mp==1,err))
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

int main(int argc, char **argv)
{
    const int type = (argc>1 && std::string(argv[1])=="metal") ? 1 : 2;
    bool ok = true;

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

    std::printf("%s\n",ok ? "seastate_device_test PASSED" : "seastate_device_test FAILED");
    return ok ? 0 : 1;
}
