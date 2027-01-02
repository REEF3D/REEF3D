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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"seastate_device.h"
#include"seastate_device_kernels.h"
#include"seastate_grid.h"
#include"seastate_dispersion.h"
#include<algorithm>
#include<atomic>
#include<chrono>
#include<cmath>
#include<cstring>
#include<thread>
#include<functional>

namespace
{
    const double pi = 3.14159265358979323846;
    const double grav = seastate_gravity;
    const double dia_lambda = 0.25, dia_C = 3.0e7;      // as seastate_source.cpp
    const double tail_p = 4.0;

    // the DIA of A 769 2 of a cell (slot >= 0) as one threadgroup of the GPU computes it (k_mpcell, k_cmpcell): the
    // phases of its items one after the other
    void sdm_cell(const sdk_kern::sdk_par &K, const sdk_kern::sdt_par &T, int c, const float *Nc, const float *qt,
                  const float *fr, const float *cp, const float *A, const float *B, const int *slot, float *NS, const int *cs,
                  const int *col, float *kept, float *tg)
    {
        using namespace sdk_kern;
        const int nj = sdm_nj(K), n = 2*nj*K.ndir;
        std::vector<sdm_own> own;
        own.resize(size_t(n));
        std::vector<sdm_col> cl;
        cl.resize(size_t(K.ndir));

        for(int m=0; m<K.ndir; ++m)
        {
        cl[m] = sdm_cols(K,m);
            for(int j=0; j<nj; ++j)
            sdm_load(K,T,4,j,m,Nc,qt,fr,tg);
        }
        for(int i=0; i<n; ++i)
        own[i] = sdm_inter(K,cl[i%K.ndir],i/K.ndir,i%K.ndir,cp[16*c+8],fr,tg);
        for(int i=0; i<n; ++i)
        own[i] = sdm_pass1(K,T,cl[i%K.ndir],c,i/K.ndir,i%K.ndir,fr,A,B,slot[c],NS,cs,col,kept,tg,own[i]);
        for(int i=0; i<n; ++i)
        sdm_fold(K,i/K.ndir,i%K.ndir,own[i],tg);
        for(int i=0; i<n; ++i)
        sdm_pass2(K,T,cl[i%K.ndir],c,i/K.ndir,i%K.ndir,fr,cs,col,kept,tg,own[i]);
    }

    // 0126: the DIA of A 769 0, 1 of a cell (k_dcell, k_cdcell) in the same way
    void sdd_cell(const sdk_kern::sdk_par &K, const sdk_kern::sdt_par &T, int c, const float *Nc, const float *qt,
                  const float *fr, const float *cp, float *S, float *L, float *tg)
    {
        using namespace sdk_kern;
        const int nj = sdm_nj(K), n = 2*nj*K.ndir;
        std::vector<sdd_sum> own;
        own.resize(size_t(n));
        std::vector<sdm_col> cl;
        cl.resize(size_t(K.ndir));
        for(sdd_sum &x : own)
        x.s = x.l = 0.0f;

        for(int m=0; m<K.ndir; ++m)
        {
        cl[m] = sdm_cols(K,m);
            for(int j=0; j<nj; ++j)
            sdm_load(K,T,3,j,m,Nc,qt,fr,tg);
        }
        for(int h=0; h<2; ++h)
        {
        for(int i=0; i<n; ++i)
        own[i] = sdd_inter(K,cl[i%K.ndir],h,i/K.ndir,i%K.ndir,cp[16*c+8],fr,tg,own[i]);
        for(int i=0; i<n; ++i)
        own[i] = sdd_gather(K,cl[i%K.ndir],h,i/K.ndir,tg,own[i]);
        }
        for(int i=0; i<n; ++i)
        sdd_out(K,c,i/K.ndir,i%K.ndir,fr,own[i],S,L);
    }

    // the reference device (N 60 2): the kernels in loops, the cells shared out to threads
    class seastate_device_reference final : public seastate_device
    {
    public:
        explicit seastate_device_reference(int nt_) : nt(std::max(nt_,1)) {}

        const char *name() const override {return "reference device (CPU)";}

        bool setup(const seastate_grid &g, int ns, bool mp_, std::string &err) override
        {
            if(!supported(g,err,false))
            return false;

            nslot = ns;
            mp = mp_;
            tables(g,&K,fr);
            K.ncell = ns;

            const size_t nb = size_t(ns)*g.nbin;
            // N and the DIA results per cell and bin from their first use on (cell_arrays)
            vk.assign(size_t(ns)*g.nsig,0.0f);
            vd.assign(ns,0.0f);
            vc.assign(ns,0.0f);
            if(mp)
            {
            vR.assign(nb,1.0f);
            vSA.assign(nb,0.0f);
            vSB.assign(nb,1.0f);
            vNS.assign(nb,-1.0f);
            vSlot.assign(ns,-1);
            }
            W.assign(nt,std::vector<float>(size_t(K.nrow)*K.ndir*(mp ? 6 : 8),0.0f));
            mpcell = mp && sdk_kern::sdm_fits(K)!=0;
            mpdia = mpcell;
            vtg.assign(nt,std::vector<float>(mpcell ? size_t(sdk_kern::sdm_floats(K)) : 1,0.0f));

            pk = vk.data(); pd = vd.data();
            pSA = mp ? vSA.data() : nullptr; pSB = mp ? vSB.data() : nullptr; pNS = mp ? vNS.data() : nullptr;
            pSlot = mp ? vSlot.data() : nullptr;
            bytes = 4.0*(double(nb)*(mp ? 4.0 : 0.0) + double(ns)*(g.nsig+3) + double(nt)*double(W[0].size()));
            return true;
        }

        bool cell_arrays(std::string&) override
        {
            if(!vN.empty())
            return true;
            const size_t nb = size_t(nslot)*size_t(K.nbin);
            vN.assign(nb,0.0f);
            vA.assign(nb,0.0f);
            vB.assign(nb,0.0f);
            pN = vN.data(); pA = vA.data(); pB = vB.data();
            bytes += 4.0*3.0*double(nb);
            return true;
        }

        bool evaluate(int n, std::string &err) override
        {
            cell_arrays(err);
            run(std::min(n,nslot),mp ? 3 : 0);
            ++calls;
            return true;
        }

        bool start(int n, std::string &err) override
        {
            cell_arrays(err);
            if(mp)
            run(std::min(n,nslot),1);
            return true;
        }

        bool finish(int n, std::string&) override
        {
            if(mp)
            {
            run(std::min(n,nslot),2);
            ++calls;
            }
            return true;
        }

        bool terms(const seastate_grid &g, const seastate_source_param &sp, int width, const int *col_, std::string &err) override
        {
            if(!terms_supported(sp,err))
            return false;

            terms_tables(g,sp,mp,width,&T,tf);
            T.ncell = nslot;
            col.assign(col_,col_+2*g.ndir);
            vcg.assign(size_t(nslot)*g.nsig,0.0f);
            vus.assign(3*size_t(nslot),0.0f);
            vcs.assign(nslot,0);
            vn0.assign(mp ? size_t(nslot)*g.nbin : 1,0.0f);
            // 0107: the kept terms from the first fill that keeps them (kept_alloc)
            nkept = size_t(nslot)*2*g.nsig*width;
            vkept.clear();
            pkept = nullptr;
            tlocal = (T.dia==0 && !mp && T.tri==0 && T.st4==0);
            // 0126: the DIA of A 769 0, 1 per cell (sdd_*)
            dcell = T.dia!=0 && !mp && sdk_kern::sdd_fits(K)!=0;
            mpdia = mpcell || dcell;
            if(dcell)
            vtg.assign(nt,std::vector<float>(size_t(sdk_kern::sdd_floats(K)),0.0f));
            vcp.assign(16*size_t(nslot),0.0f);
            vrc.assign(4*size_t(nslot)*g.nsig,0.0f);
            vrows.assign(size_t(nslot)*g.nsig,0.0f);
            if(!mp)
            {
            vSA.assign(1,0.0f);
            vSB.assign(1,0.0f);
            vSlot.assign(1,-1);
            }
            pcg = vcg.data(); pus = vus.data(); pcs = vcs.data(); pn0 = vn0.data(); pcp = vcp.data();
            bytes += 4.0*(double(vcg.size()+vus.size()+vcs.size()+vn0.size()+vkept.size()+vcp.size()+vrc.size()+vrows.size()));
            // 0101: ST4, the state per cell, the first frequency of the tail per slot, the scratch of sds_wind per thread
            vs4.assign(16*size_t(nslot),0.0f);
            ps4 = vs4.data();
            if(T.st4!=0)
            {
            st4_tables(g,sp,&S4,st4t);
            S4.ncell = nslot;
            vstail.assign(nslot,float(g.nsig));
            vtg4.assign(nt,std::vector<float>(size_t(sds_floats(S4)),0.0f));
            bytes += 4.0*double(vs4.size()+vstail.size()+st4t.size());
            }
            else
            vstail.assign(1,0.0f);
            tset = true;
            return true;
        }

        bool fill(int n, float rdt, std::string &err) override
        {
            using namespace sdk_kern;
            n = std::min(n,nslot);
            const auto t0 = std::chrono::steady_clock::now();
            std::atomic<int> next(0);
            sdt_par Tn = T;
            Tn.ncell = n;
            Tn.rdt = rdt;
            // 0107: no kept terms where the sweeps evaluate them (jit); else kept from here on
            Tn.jit = jit ? 1 : 0;
            if(!jit)
            kept_alloc();
            // the kernels read the spectra and N_old from the pools (the gather only k and c_g): with k_mpcell, and
            // without the DIA (the other source terms alone)
            Tn.pool = (gather && (mp ? mpcell : (T.dia==0 || dcell))) ? 1 : 0;
            if(Tn.pool==1 && qread && (!mp || mpcell) && !wq.empty())
            Tn.pool = 2;
            if(Tn.pool==0 || T.dia!=0 || mp)
            cell_arrays(err);
            const float *rN = Tn.pool==2 ? wq.data() : (Tn.pool!=0 ? wN : pN);
            const float *rN0 = Tn.pool==2 ? n0q() : (Tn.pool!=0 ? wN0 : pn0);

            auto work = [&](int t)
            {
                sdk_par Kc = K;
                float *w = W[t].data();

                for(;;)
                {
                const int c0 = next.fetch_add(8,std::memory_order_relaxed);
                if(c0>=n)
                break;
                const int c1 = std::min(c0+8,n);

                    if(gather)
                    for(int c=c0; c<c1; ++c)
                    for(int b=0; b<(Tn.pool!=0 ? T.nsig : T.nbin); ++b)
                    sdt_gather(Tn,c,b,pcs,wN,wN0,woff.data(),woff0.data(),wk.data(),wcg.data(),pN,pn0,pk,pcg);

                    for(int c=c0; c<c1; ++c)
                    {
                    Kc.cell0 = c;

                    // 0106: from the quadrant blocks the rows are the sums the sweeps keep
                    for(int l=0; l<T.nsig; ++l)
                    if(Tn.pool==2 && rsload)
                    sdt_rsrows(Tn,c,l,pcs,wrs.data(),vrows.data());
                    else
                    sdt_rows(Tn,c,l,rN,pcs,woff.data(),wtab.data(),vrows.data());

                    // 0101: ST4 before the other terms (one lane, the order of seastate_st4)
                    if(T.st4!=0)
                    sds_wind(S4,Tn,c,0,1,st4t.data(),rN,pcs,woff.data(),wtab.data(),pk,pcg,vrows.data(),ps4,pus,vstail.data(),
                             col.data(),pkept,vtg4[t].data());

                    sdt_cell(Tn,c,vrows.data(),pk,pcg,pd,pus,pcs,tf.data(),pcp,vrc.data(),vSlot.data(),ps4);

                        if(dcell)
                        sdd_cell(K,Tn,c,rN + sdt_nb(Tn,c,pcs,woff.data()),wtab.data(),fr.data(),pcp,vA.data(),vB.data(),vtg[t].data());
                        else if(T.dia!=0 && !mp)
                        {
                        sdk_moments(K,c,pN,fr.data(),pk,pd,vc.data());
                        for(int l=0; l<K.nrow; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_sa_all(Kc,m,l,0,pN,fr.data(),vc.data(),w);
                        for(int l=0; l<K.nsig; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_gather(Kc,m,l,0,fr.data(),w,vA.data(),vB.data());
                        }

                    if(Tn.jit==0)
                    for(int m=0; m<T.ndir; ++m)
                    sdt_bins(Tn,c,m,rN,rN0,woff.data(),woff0.data(),pk,pus,pcs,tf.data(),col.data(),pcp,vrc.data(),vA.data(),vB.data(),wtab.data(),pkept,
                             vSA.data(),vSB.data());

                        if(mp && mpcell)
                        {
                        // stage 8: the DIA of A 769 2 of the cell as one threadgroup of the GPU computes it
                        float *tg = vtg[t].data();
                        if(vSlot[c]>=0)
                        sdm_cell(K,Tn,c,rN + sdt_nb(Tn,c,pcs,woff.data()),wtab.data(),fr.data(),pcp,vSA.data(),vSB.data(),vSlot.data(),
                                 vNS.data(),pcs,col.data(),pkept,tg);
                        }
                        else if(mp)
                        {
                        sdk_moments(K,c,pN,fr.data(),pk,pd,vc.data());
                        for(int l=0; l<K.nrow; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_mp_all(Kc,m,l,0,pN,fr.data(),vc.data(),w);
                        Kc.gonly = 0;
                        for(int l=0; l<K.nsig; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_mp_gather(Kc,m,l,0,pN,fr.data(),w,vR.data(),vA.data(),vB.data());
                        for(int l=0; l<K.nsig; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_mp_ratio(Kc,m,l,0,pN,vSA.data(),vSB.data(),vA.data(),vB.data(),vSlot.data(),vNS.data(),vR.data());
                        Kc.gonly = 1;
                        for(int l=0; l<K.nsig; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_mp_gather(Kc,m,l,0,pN,fr.data(),w,vR.data(),vA.data(),vB.data());
                        Kc.gonly = 0;
                        for(int m=0; m<T.ndir; ++m)
                        sdt_add(Tn,c,m,pcs,col.data(),vSlot.data(),vA.data(),vB.data(),pkept);
                        }
                    }
                }
            };

            std::vector<std::thread> th;
            for(int t=1; t<nt && t<n; ++t)
            th.emplace_back(work,t);
            work(0);
            for(auto &x : th)
            x.join();

            seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            ++calls;
            return true;
        }

        bool sweep_init(int nslot_, int width, const std::vector<float> &tab, const std::vector<float> &nup,
                        const std::vector<int> (&diag)[4], const std::vector<int> (&dstart)[4], std::string&) override
        {
            swn = nslot_;
            swidth = width;
            wtab = tab;
            wnup = nup;
            if(wnup.empty()) wnup.assign(1,0.0f);
            for(int q=0; q<4; ++q)
            {
            wdiag[q] = diag[q];
            wds[q] = dstart[q];
            }
            const size_t ns = size_t(K.nsig);
            woff.assign(swn,0); woff0.assign(swn,0); wnb.assign(size_t(nbs)*swn,-1); wneed.assign(swn,1);
            wcg.assign(size_t(swn+xrow)*ns,0.0f); wk.assign(swn*ns,0.0f); war.assign(swn*ns,0.0f); wdd.assign(4*size_t(swn),0.0f);
            wcu.assign(8*size_t(swn+xrow),0.0f);
            whj.assign(swn,0.0f); wact.assign(12*swn*ns,0.0f);
            wq.assign(size_t(swn)*K.nbin,0.0f);
            pq = wq.data();
            // 0106: the sums of the rows per quadrant, act summed per slot (4 quadrants, at the same time)
            // 0107: per slot the cell of the fill and the marks of the scaled cells, the factor of the scaling
            wjx.assign(5*size_t(swn),0);
            for(int s=0; s<swn; ++s)
            wjx[5*size_t(s)] = -1;
            wsc.assign(swn,1.0f);
            pjx = wjx.data();
            psc = wsc.data();
            wrs.assign(4*swn*ns,0.0f);
            wasum.assign(12*size_t(swn),0.0f);
            prs = wrs.data();
            pasum = wasum.data();
            poff = woff.data(); poff0 = woff0.data(); pnb = wnb.data(); pneed = wneed.data();
            pscg = wcg.data(); psk = wk.data(); par = war.data(); pdd = wdd.data(); phj = whj.data(); pact = wact.data();
            pcu = wcu.data();
            bytes += 4.0*double(woff.size()*2 + wnb.size() + wneed.size() + wcg.size()*3 + wdd.size() + whj.size() + wact.size() + wq.size()
                                + wrs.size() + wasum.size());
            sset = true;
            return true;
        }

        bool sweep_pools(float *Npool, size_t, const float *N0pool, size_t, std::string&) override
        {
            wN = Npool;
            wN0 = N0pool;
            return true;
        }

        float *sw_bnd(int nspec) override
        {
            const size_t n = std::max<size_t>(1,size_t(nspec))*size_t(K.nbin);
            if(wB.size()<n)
            wB.resize(n,0.0f);
            return wB.data();
        }

        // the cells of a diagonal on the threads (the kernel of the GPU, one cell and frequency per work item)
        bool sweep(const seastate_sweep_par &Q, int d0, int d1, std::string&) override
        {
            using namespace sdk_kern;
            const auto t0 = std::chrono::steady_clock::now();
            sdw_par P = sweep_par(Q);
            const sdt_par Tj = T;           // 0107: the constants of the terms for the rows (P.jit)
            const std::vector<int> &dg = wdiag[Q.q], &st = wds[Q.q];
            if(wB.empty()) sw_bnd(1);
            // 0101: a cell scaled in a quadrant after the first (mode 1) takes the tail of ST4 of its new terms in this
            // sweep only, the later sweeps that of the fill (as seastate_implicit::cell: c.tail of the sweep of qfill)
            std::vector<std::pair<int,float>> tkeep;
            if(T.st4!=0)
            for(const seastate_cap &x : capv)
            if(x.mode==1)
            tkeep.push_back({x.slot,vstail[size_t(x.slot)]});

            const size_t de = (d1<0) ? st.size()-1 : std::min(st.size()-1,size_t(d1));
            // 0094: the cells the maximum energy scales; 0103: all before the first diagonal: the scaling and the terms of a
            // cell need its own spectrum alone, and the cells of the diagonals before it do not read it (upwind)
            if(!capv.empty())
            caps(0,int(capv.size()),Q.ma,Q.nq,P.rdt);
            for(size_t d=size_t(std::max(d0,0)); d<de; ++d)
            {
            const int a = st[d], n = st[d+1]-st[d];
            // 0099: with the frequency shift a work item per cell, its frequencies in order (k_sweepf); 0101: so with the
            // tail of ST4 (its rows after the solve of the others)
            const bool percell = P.fs!=0 || P.tail!=0;
            const int nw = percell ? n : n*K.nsig;
            const int nth = std::min(nt,std::max(1,nw/256));
            std::atomic<int> next(0);
                auto work = [&](int)
                {
                    for(;;)
                    {
                    const int x0 = next.fetch_add(64,std::memory_order_relaxed);
                    if(x0>=nw)
                    break;
                    for(int x=x0; x<std::min(x0+64,nw); ++x)
                    if(percell)
                    {
                        // 0099: as k_sweepf, the rows of the quadrant of the cell before its solve
                        const int s0 = dg[a + x];
                        std::vector<float> X(P.fs!=0 ? size_t(K.nsig)*size_t(P.nq) : size_t(1));
                        if(P.fs!=0)
                        {
                        const float *Nr = wq.data() + size_t(s0)*K.nbin + size_t(P.col0)*K.nsig;
                        std::copy(Nr,Nr + X.size(),X.begin());
                        }
                        const int lt = P.tail!=0 ? int(vstail[size_t(s0)]) : K.nsig;
                        for(int l=0; l<K.nsig; ++l)
                        if(l<lt)
                        sdw_solve(P,s0,l,wq.data(),n0q(),pkept,wcg.data(),wk.data(),
                                  war.data(),wdd.data(),wnb.data(),wB.data(),whj.data(),wtab.data(),wnup.data(),wneed.data(),
                                  wact.data(),nullptr,wcu.data(),P.fs!=0 ? X.data() : nullptr,wrs.data(),Tj,tf.data(),pcp,vrc.data(),pus,wjx.data(),wsc.data(),vcp2.data(),vrc2.data());
                        // 0101: the diagnostic tail of ST4 (k_sweepf after its barrier)
                        if(P.tail!=0)
                        for(int l=lt; l<K.nsig; ++l)
                        sdw_tail(P,s0,l,lt,wq.data(),wcg.data(),wk.data(),wtab.data(),wneed.data(),wact.data(),wrs.data());
                    }
                    else
                    sdw_solve(P,dg[a + x/K.nsig],x%K.nsig,wq.data(),n0q(),pkept,wcg.data(),wk.data(),
                              war.data(),wdd.data(),wnb.data(),wB.data(),whj.data(),wtab.data(),wnup.data(),wneed.data(),
                              wact.data(),nullptr,wcu.data(),nullptr,wrs.data(),Tj,tf.data(),pcp,vrc.data(),pus,wjx.data(),wsc.data(),vcp2.data(),vrc2.data());
                    }
                };
                if(nth<=1)
                work(0);
                else
                {
                std::vector<std::thread> th;
                for(int t=1; t<nth; ++t)
                th.emplace_back(work,t);
                work(0);
                for(auto &x : th)
                x.join();
                }
            }
            capv.clear();
            for(const auto &x : tkeep)
            vstail[size_t(x.first)] = x.second;
            // 0106: act summed per slot after the last diagonal
            if(P.act!=0 && d1<0)
            asums(P,wact.data(),wasum.data());
            sweep_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return true;
        }

        // the quadrants qs at the same time, steps k0 <= k < k1 (k1 < 0: to the last); the theta ends from the
        // snapshot taken with k0 = 0
        bool sweep_qc(const seastate_sweep_par *Q, const int *qs, int nq, int k0, int k1, std::string&) override
        {
            using namespace sdk_kern;
            const auto t0 = std::chrono::steady_clock::now();
            if(wB.empty()) sw_bnd(1);
            const size_t ns = size_t(K.nsig);
            if(wTe.size()<size_t(swn)*4*ns*2)
            wTe.assign(size_t(swn)*4*ns*2,0.0f);
            const size_t astr = size_t(3)*swn*K.nsig;
            const std::vector<int> &st = qc_lists(qs,nq);
            const sdt_par Tj = T;
            const int nst = int(st.size())-1;
            const int e1 = (k1<0) ? nst : std::min(nst,k1);

            sdw_par PP[4];
            for(int k=0; k<nq; ++k)
            {
            PP[qs[k]] = sweep_par(Q[qs[k]]);
            PP[qs[k]].snap = 1;
            }

            auto run = [&](int nw, const std::function<void(int)> &f)
            {
                const int nth = std::min(nt,std::max(1,nw/256));
                std::atomic<int> next(0);
                auto work = [&](int)
                {
                    for(;;)
                    {
                    const int x0 = next.fetch_add(64,std::memory_order_relaxed);
                    if(x0>=nw)
                    break;
                    for(int x=x0; x<std::min(x0+64,nw); ++x)
                    f(x);
                    }
                };
                if(nth<=1)
                work(0);
                else
                {
                std::vector<std::thread> th;
                for(int t=1; t<nth; ++t)
                th.emplace_back(work,t);
                work(0);
                for(auto &x : th)
                x.join();
                }
            };

            if(k0<=0)
            for(int k=0; k<nq; ++k)
            {
            const sdw_par &P = PP[qs[k]];
            run(swn*K.nsig,[&](int x) {sdw_snap(P,x/K.nsig,x%K.nsig,wq.data(),wtab.data(),wneed.data(),wTe.data());});
            }

            size_t ci = 0;
            for(int k=std::max(k0,0); k<e1; ++k)
            {
                // 0094: the cells the maximum energy scales at this step, quadrant after quadrant, before it
                while(ci<capv.size() && capv[ci].step<k)
                ++ci;
                while(ci<capv.size() && capv[ci].step==k)
                {
                    size_t cj = ci;
                    const int qq = capv[ci].q;
                    while(cj<capv.size() && capv[cj].step==k && capv[cj].q==qq)
                    ++cj;
                    caps(int(ci),int(cj),Q[qq].ma,Q[qq].nq,Q[qq].rdt);
                    ci = cj;
                }
            const int a = st[k], nw = (st[k+1]-st[k])*K.nsig;
                run(nw,[&](int x)
                {
                const int it = a + x/K.nsig, q = qcq[size_t(it)];
                sdw_solve(PP[q],qcs[size_t(it)],x%K.nsig,wq.data(),n0q(),pkept,wcg.data(),wk.data(),
                          war.data(),wdd.data(),wnb.data(),wB.data(),whj.data(),wtab.data(),wnup.data(),wneed.data(),
                          wact.data()+size_t(q)*astr,wTe.data(),wcu.data(),nullptr,wrs.data(),Tj,tf.data(),pcp,vrc.data(),pus,wjx.data(),wsc.data(),vcp2.data(),vrc2.data());
                });
            }
            capv.clear();
            if(k1<0)
            for(int k=0; k<nq; ++k)
            if(PP[qs[k]].act!=0)
            asums(PP[qs[k]],wact.data()+size_t(qs[k])*astr,wasum.data()+size_t(qs[k])*3*swn);
            sweep_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return true;
        }

        // 0094: the cells the maximum energy scales in the next sweep
        bool cap_set(const std::vector<seastate_cap> &v, std::string&) override
        {
            capv = v;
            // 0107: the parameters of a cell scaled for one quadrant alone
            if(jit)
            {
            vcp2.assign(16*std::max<size_t>(1,v.size()),0.0f);
            vrc2.assign(4*size_t(K.nsig)*std::max<size_t>(1,v.size()),0.0f);
            }
            capE.assign(std::max<size_t>(1,v.size()),0.0f);
            capS.assign(std::max<size_t>(1,v.size()),0);
            pcapE = capE.data();
            pcapS = capS.data();
            return true;
        }

        // 0093: the pools into the quadrant blocks of the sweeps and back (threads over the slots)
        bool sweep_load(bool n0, std::string &err) override
        {
            if(!sset || wN==nullptr)
            {
                err = "sweep_load before sweep_init and sweep_pools";
                return false;
            }
            qcopy(true,wN,woff.data(),wq.data());
            if(n0 && wN0!=wN)
            {
                if(wq0.size()!=wq.size())
                wq0.assign(wq.size(),0.0f);
                qcopy(true,const_cast<float*>(wN0),woff0.data(),wq0.data());
            }
            // 0106: the sums of the rows of the blocks just loaded
            if(rsload)
            {
                using namespace sdk_kern;
                sdw_par P;
                std::memset(&P,0,sizeof(P));
                P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin;
                slots([&](int s) {for(int l=0; l<K.nsig; ++l) sdw_rsum(P,s,l,wq.data(),wtab.data(),wrs.data());});
            }
            return true;
        }

        bool sweep_hs(const std::vector<float> &hw, std::string&) override
        {
            using namespace sdk_kern;
            sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin;
            whpart.resize(size_t(swn)*K.nsig);
            whs.resize(size_t(std::max(swn,1)));
            phs = whs.data();
            std::atomic<int> next(0);
            auto work = [&](int)
            {
                for(;;)
                {
                const int s0 = next.fetch_add(64,std::memory_order_relaxed);
                if(s0>=swn)
                break;
                for(int s=s0; s<std::min(s0+64,swn); ++s)
                {
                for(int l=0; l<K.nsig; ++l)
                if(rsload)
                sdh_rs(P,s,l,wrs.data(),hw.data(),whpart.data());
                else
                sdh_row(P,s,l,wq.data(),wtab.data(),hw.data(),whpart.data());
                sdh_slot(P,s,whpart.data(),whs.data());
                }
                }
            };
            std::vector<std::thread> th;
            for(int t=1; t<nt && t*64<swn; ++t)
            th.emplace_back(work,t);
            work(0);
            for(auto &x : th)
            x.join();
            return true;
        }

        bool sweep_store(std::string&) override
        {
            qcopy(false,wN,woff.data(),wq.data());
            return true;
        }

    private:

        std::vector<float> wTe, wq, wq0, whpart, whs, wrs, wasum, wsc, vcp2, vrc2;
        std::vector<int> wjx;
        size_t nkept = 0;

        void kept_make() override {kept_alloc();}

        // 0107: the kept terms, from the first fill that keeps them
        void kept_alloc()
        {
            if(!vkept.empty() || nkept==0)
            return;
            vkept.assign(nkept,0.0f);
            pkept = vkept.data();
            bytes += 4.0*double(nkept);
        }

        // f(slot) for all slots on the threads
        void slots(const std::function<void(int)> &f)
        {
            std::atomic<int> next(0);
            auto work = [&](int)
            {
                for(;;)
                {
                const int s0 = next.fetch_add(64,std::memory_order_relaxed);
                if(s0>=swn)
                break;
                for(int s=s0; s<std::min(s0+64,swn); ++s)
                f(s);
                }
            };
            std::vector<std::thread> th;
            for(int t=1; t<nt && t*64<swn; ++t)
            th.emplace_back(work,t);
            work(0);
            for(auto &x : th)
            x.join();
        }

        // 0106: act of a sweep summed per slot (k_asum)
        void asums(const sdk_kern::sdw_par &P, const float *act, float *asum)
        {
            slots([&](int s) {sdk_kern::sdw_asum(P,s,act,asum);});
        }
        std::vector<seastate_cap> capv;
        std::vector<float> capE;
        std::vector<int> capS;

        // 0094: the entries a .. b-1 (one step and quadrant: directions ma .. ma+nq-1) as the kernels of the GPU do
        // them: scaled (k_cscale), then their terms (k_crows, k_ccell, k_cbins); the cells of a step are independent
        void caps(int a, int b, int ma, int nq, float rdt)
        {
            using namespace sdk_kern;
            sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin; P.width = swidth;
            sdt_par Tn = T;
            Tn.pool = 1;
            Tn.rdt = rdt;
            Tn.jit = jit ? 1 : 0;
            std::vector<float> dum(1,0.0f);
            auto one = [&](int e)
            {
                const seastate_cap &x = capv[size_t(e)];
                std::vector<float> tg(size_t(K.nsig)+1,0.0f);
                for(int l=0; l<K.nsig; ++l)
                sdc_row(P,x.slot,l,wq.data(),wtab.data(),tg.data());
                sdc_factor(Tn,x.cell,pd,tf.data(),tg.data(),&capE[size_t(e)],&capS[size_t(e)]);
                pcp[x.cell*16+14] = tg[size_t(K.nsig)];
                for(int b=0; b<K.nbin; ++b)
                sdc_scale(P,x.slot,b,wtab.data(),wq.data(),wN,woff.data(),tg.data());
                for(int l=0; l<K.nsig; ++l)
                sdc_rs(P,x.slot,l,tg[size_t(K.nsig)],wrs.data());
                // 0107: the factor that scaled the spectrum since the parameters of the cell were written
                if(tg[size_t(K.nsig)]<1.0f)
                wsc[size_t(x.slot)] *= tg[size_t(K.nsig)];
                if(!(x.mode==3 || capS[size_t(e)]!=0))
                return;
                for(int l=0; l<K.nsig; ++l)
                sdt_rows(Tn,x.cell,l,wN,pcs,woff.data(),wtab.data(),vrows.data());
                // 0101: ST4 of the scaled spectrum (the directions sdt_bins writes below)
                if(T.st4!=0)
                {
                sds_par Sc = S4;
                if(x.mode<2)
                {
                Sc.wa = ma;
                Sc.wb = ma+nq-1;
                }
                std::vector<float> tg4(size_t(sds_floats(S4)),0.0f);
                sds_wind(Sc,Tn,x.cell,0,1,st4t.data(),wN,pcs,woff.data(),wtab.data(),pk,pcg,vrows.data(),ps4,pus,vstail.data(),
                         col.data(),pkept,tg4.data());
                }
                // 0107 (no kept terms): scaled for this quadrant alone, the parameters for its sweep beside those of the cell
                if(Tn.jit!=0 && x.mode<2)
                {
                sdc_cellalt(Tn,e,x.slot,x.cell,x.q,vrows.data(),pk,pcg,pd,pus,pcs,tf.data(),pcp,vSlot.data(),ps4,wjx.data(),
                            vcp2.data(),vrc2.data());
                return;
                }
                sdt_cell(Tn,x.cell,vrows.data(),pk,pcg,pd,pus,pcs,tf.data(),pcp,vrc.data(),vSlot.data(),ps4);
                sdc_unscale(Tn,x.cell,pcp);
                pcp[x.cell*16+1] = float(int(pcp[x.cell*16+1]) | 1);
                if(x.mode>=2)
                whj[size_t(x.slot)] = pcp[x.cell*16+2];
                // 0107: the parameters of the cell are those of the scaled spectrum now
                if(Tn.jit!=0)
                {
                wsc[size_t(x.slot)] = 1.0f;
                return;
                }
                // 0104: with the DIA of A 769 2 the terms of all directions, those of the quadrant kept (mode 1)
                const bool dmp = mp && mpcell;
                sdt_par Tc = Tn;
                Tc.wa = ma;
                Tc.wn = x.mode>=2 ? 0 : nq;
                if(dmp)
                vSlot[size_t(x.cell)] = pcp[x.cell*16]>0.0f ? x.slot : -1;
                // 0126: the DIA of A 769 0, 1 of the scaled spectrum
                if(dcell)
                {
                    std::vector<float> td(size_t(sdd_floats(K)),0.0f);
                    sdd_cell(K,Tc,x.cell,wN + sdt_nb(Tc,x.cell,pcs,woff.data()),wtab.data(),fr.data(),pcp,vA.data(),vB.data(),td.data());
                }
                for(int m=0; m<K.ndir; ++m)
                if(dmp || sdt_kw(Tc,m))
                sdt_bins(Tc,x.cell,m,wN,dmp ? wN0 : wN,woff.data(),dmp ? woff0.data() : woff.data(),pk,pus,pcs,tf.data(),
                         col.data(),pcp,vrc.data(),dcell ? vA.data() : dum.data(),dcell ? vB.data() : dum.data(),wtab.data(),pkept,dmp ? vSA.data() : dum.data(),
                         dmp ? vSB.data() : dum.data());
                if(dmp && vSlot[size_t(x.cell)]>=0)
                {
                    std::vector<float> tm(size_t(sdm_floats(K)),0.0f);
                    float *tgm = tm.data();
                    sdm_cell(K,Tc,x.cell,wN + sdt_nb(Tc,x.cell,pcs,woff.data()),wtab.data(),fr.data(),pcp,vSA.data(),vSB.data(),
                             vSlot.data(),vNS.data(),pcs,col.data(),pkept,tgm);
                }
            };
            std::atomic<int> next(a);
            auto work = [&](int)
            {
                for(;;)
                {
                const int e = next.fetch_add(1,std::memory_order_relaxed);
                if(e>=b)
                break;
                one(e);
                }
            };
            std::vector<std::thread> th;
            for(int t=1; t<nt && t<b-a; ++t)
            th.emplace_back(work,t);
            work(0);
            for(auto &x : th)
            x.join();
        }

        const float *n0q() const {return (wN0!=wN && !wq0.empty()) ? wq0.data() : wq.data();}

        void qcopy(bool load, float *pool, const int *of, float *q)
        {
            using namespace sdk_kern;
            sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin;
            std::atomic<int> next(0);
            auto work = [&](int)
            {
                for(;;)
                {
                const int s0 = next.fetch_add(64,std::memory_order_relaxed);
                if(s0>=swn)
                break;
                for(int s=s0; s<std::min(s0+64,swn); ++s)
                for(int b=0; b<K.nbin; ++b)
                if(load)
                sdw_load(P,s,b,pool,of,wtab.data(),q);
                else
                sdw_store(P,s,b,pool,of,wtab.data(),q);
                }
            };
            std::vector<std::thread> th;
            for(int t=1; t<nt && t*64<swn; ++t)
            th.emplace_back(work,t);
            work(0);
            for(auto &x : th)
            x.join();
        }
        std::vector<int> qcq, qcs, qcst;
        int qcmask = -1;

        // the cells of step k of all quadrants qs (step k: diagonal k of every quadrant), their quadrant in qcq
        const std::vector<int> &qc_lists(const int *qs, int nq)
        {
            int mask = 0;
            for(int k=0; k<nq; ++k)
            mask |= 1<<qs[k];
            if(mask==qcmask)
            return qcst;
            qcmask = mask;
            qcq.clear(); qcs.clear(); qcst.clear();
            int nst = 0;
            for(int k=0; k<nq; ++k)
            nst = std::max(nst,int(wds[qs[k]].size())-1);
            for(int d=0; d<nst; ++d)
            {
            qcst.push_back(int(qcs.size()));
                for(int k=0; k<nq; ++k)
                {
                const std::vector<int> &sv = wds[qs[k]];
                if(d+1<int(sv.size()))
                for(int x=sv[d]; x<sv[d+1]; ++x)
                {
                qcq.push_back(qs[k]);
                qcs.push_back(wdiag[qs[k]][x]);
                }
                }
            }
            qcst.push_back(int(qcs.size()));
            return qcst;
        }

        sdk_kern::sdw_par sweep_par(const seastate_sweep_par &Q) const
        {
            sdk_kern::sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin; P.width = swidth;
            P.q = Q.q; P.ma = Q.ma; P.nq = Q.nq; P.mlo = Q.mlo; P.mhi = Q.mhi; P.col0 = Q.col0; P.refr = Q.refr;
            P.lim = Q.lim; P.hasnup = Q.hasnup; P.act = Q.act; P.so = Q.so; P.cur = Q.cur; P.fs = Q.fs; P.comp = Q.comp;
            P.tail = (Q.tail!=0 && T.st4!=0) ? 1 : 0;
            P.jit = jit ? 1 : 0;
            P.rdt = Q.rdt; P.limiter = Q.limiter; P.limdt = Q.limdt;
            P.grav = float(grav); P.pi = float(pi);
            return P;
        }

        int swn = 0, swidth = 0;
        std::vector<float> wtab, wnup, wB, wcg, wk, war, wdd, whj, wact, wcu;
        std::vector<int> wdiag[4], wds[4], woff, woff0, wnb, wneed;
        float *wN = nullptr;
        const float *wN0 = nullptr;

        // the moments and the DIA of every cell (part 0). A 769 2: the gains and loss rates with ratios 1 (part 1),
        // the ratios and the gains with them (part 2), or both (part 3)
        void run(int n, int part)
        {
            using namespace sdk_kern;
            const auto t0 = std::chrono::steady_clock::now();
            std::atomic<int> next(0);

            auto work = [&](int t)
            {
                sdk_par Kc = K;
                float *w = W[t].data();

                for(;;)
                {
                const int c0 = next.fetch_add(8,std::memory_order_relaxed);
                if(c0>=n)
                break;
                const int c1 = std::min(c0+8,n);

                    for(int c=c0; c<c1; ++c)
                    {
                    Kc.cell0 = c;           // a batch of one cell, the scratch array of the thread

                    if(part!=2)
                    sdk_moments(K,c,pN,fr.data(),pk,pd,vc.data());

                        if(!mp)
                        {
                        for(int l=0; l<K.nrow; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_sa_all(Kc,m,l,0,pN,fr.data(),vc.data(),w);

                        for(int l=0; l<K.nsig; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_gather(Kc,m,l,0,fr.data(),w,vA.data(),vB.data());
                        }
                        else
                        {
                        for(int l=0; l<K.nrow; ++l)
                        for(int m=0; m<K.ndir; ++m)
                        sdk_mp_all(Kc,m,l,0,pN,fr.data(),vc.data(),w);

                            if(part!=2)
                            {
                            Kc.gonly = 0;
                            for(int l=0; l<K.nsig; ++l)
                            for(int m=0; m<K.ndir; ++m)
                            sdk_mp_gather(Kc,m,l,0,pN,fr.data(),w,vR.data(),vA.data(),vB.data());
                            }

                            if(part!=1)
                            {
                            for(int l=0; l<K.nsig; ++l)
                            for(int m=0; m<K.ndir; ++m)
                            sdk_mp_ratio(Kc,m,l,0,pN,vSA.data(),vSB.data(),vA.data(),vB.data(),vSlot.data(),vNS.data(),vR.data());

                            Kc.gonly = 1;
                            for(int l=0; l<K.nsig; ++l)
                            for(int m=0; m<K.ndir; ++m)
                            sdk_mp_gather(Kc,m,l,0,pN,fr.data(),w,vR.data(),vA.data(),vB.data());
                            }
                        }
                    }
                }
            };

            std::vector<std::thread> th;
            for(int t=1; t<nt && t<n; ++t)
            th.emplace_back(work,t);
            work(0);
            for(auto &x : th)
            x.join();

            seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        }

        int nt;
        sdk_kern::sdk_par K;
        sdk_kern::sdt_par T;
        std::vector<float> fr, vN, vk, vd, vc, vA, vB, vR, vSA, vSB, vNS;
        std::vector<int> vSlot;
        std::vector<float> tf, vcg, vus, vn0, vkept, vcp, vrc, vrows;
        std::vector<int> vcs, col;
        std::vector<std::vector<float>> W;
        bool mpcell = false;                        // stage 8: the DIA of A 769 2 per cell (sdm_*)
        bool dcell = false;                         // 0126: the DIA of A 769 0, 1 per cell (sdd_*)
        std::vector<std::vector<float>> vtg;        // the threadgroup memory of a cell, per thread
        // 0101: ST4 (sds_wind): its constants and tables, the state per cell, the first frequency of the tail per slot,
        // the scratch per thread
        sdk_kern::sds_par S4;
        std::vector<float> st4t, vs4, vstail;
        std::vector<std::vector<float>> vtg4;
    };
}

seastate_device *seastate_device::create(int type, int nthreads, std::string &err)
{
    if(type==1)
    return seastate_device_metal_create(err);

    if(type==2)
    return new seastate_device_reference(nthreads);

    err = "unknown device";
    return nullptr;
}

bool seastate_device::supported(const seastate_grid &g, std::string &why, bool dia)
{
    if(g.nsig<2)
    {
    why = "one frequency (no quadruplets)";
    return false;
    }

    if(!g.uniform)
    {
    why = "the directions are not uniform (A 715, A 716)";
    return false;
    }

    if(!dia)
    return true;

    sdk_kern::sdk_par K;
    std::vector<float> fr;
    tables(g,&K,fr);

    // periodic directions: an interaction reaches 2 max(idp1, idm1) directions from a bin, wrapped around once
    if(g.periodic && 2*std::max(K.idp1,K.idm1)>g.ndir)
    {
    why = "too few directions for the offsets of the DIA";
    return false;
    }

    return true;
}

int seastate_device::batch(int nrow, int ndir, int nf, int nslot, double budget)
{
    const double per = double(nrow)*ndir*double(nf)*4.0;
    return std::max(1,int(std::min(double(nslot),budget/per)));
}

// the interpolation indices and weights of the DIA and the tables per frequency, as the constructor of
// seastate_source (SWAN FAC4WW) and the row constants of seastate_source::dia_mp
void seastate_device::tables(const seastate_grid &g, void *Kv, std::vector<float> &fr)
{
    sdk_kern::sdk_par &K = *static_cast<sdk_kern::sdk_par*>(Kv);
    const double lam = dia_lambda;
    const double lnr = std::log(g.ratio), xis = g.ratio;
    const double lamm2 = (1.0-lam)*(1.0-lam), lamp2 = (1.0+lam)*(1.0+lam);
    const double delth3 = std::acos((lamm2*lamm2 + 4.0 - lamp2*lamp2)/(4.0*lamm2));
    const double delth4 = std::asin(-std::sin(delth3)*lamm2/lamp2);

    std::memset(&K,0,sizeof(K));
    K.nsig = g.nsig;
    K.ndir = g.ndir;
    K.nbin = g.nbin;
    K.per = g.periodic ? 1 : 0;
    K.dal1 = float(1.0/std::pow(1.0+lam,4.0));
    K.dal2 = float(1.0/std::pow(1.0-lam,4.0));
    K.dal3 = float(2.0/std::pow(1.0+lam,4.0)/std::pow(1.0-lam,4.0));

    const double cidp = std::fabs(delth4/g.dtheta);
    K.idp = int(cidp);
    K.idp1 = K.idp+1;
    const double widp = cidp - double(K.idp), widp1 = 1.0-widp;

    const double cidm = std::fabs(delth3/g.dtheta);
    K.idm = int(cidm);
    K.idm1 = K.idm+1;
    const double widm = cidm - double(K.idm), widm1 = 1.0-widm;

    K.isp = int(std::log(1.0+lam)/lnr);
    K.isp1 = K.isp+1;
    const double wisp = (1.0+lam - std::pow(xis,K.isp))/(std::pow(xis,K.isp1) - std::pow(xis,K.isp)), wisp1 = 1.0-wisp;

    K.ism = int(std::log(1.0-lam)/lnr);
    K.ism1 = K.ism-1;
    const double wism = (std::pow(xis,K.ism) - (1.0-lam))/(std::pow(xis,K.ism) - std::pow(xis,K.ism1)), wism1 = 1.0-wism;

    const double awg[8] = {widp*wisp, widp1*wisp, widp*wisp1, widp1*wisp1, widm*wism, widm1*wism, widm*wism1, widm1*wism1};
    for(int n=0; n<8; ++n)
    {
    K.awg[n] = float(awg[n]);
    K.swg[n] = float(awg[n]*awg[n]);
    }

    K.nrow = g.nsig - K.ism1;
    const int lhi = g.nsig - 1 - K.ism1 + K.isp1;
    K.otps = g.nsig;
    K.ors = K.otps + lhi + 1;
    K.oaf = K.ors + g.nsig;
    K.omp = K.oaf + K.nrow;
    fr.assign(size_t(K.omp + 17*K.nrow),0.0f);

    const double smax = g.sig[g.nsig-1], se = smax*std::sqrt(g.ratio);
    const double fachfr = std::pow(g.ratio,-tail_p);

    for(int l=0; l<g.nsig; ++l)
    {
    fr[l] = float(g.sig[l]*g.dtheta*g.dsig[l]);
    fr[K.ors+l] = float(1.0/(2.0*pi*g.sig[l]));
    }

    for(int l=0; l<=lhi; ++l)
    fr[K.otps+l] = float(l<g.nsig ? 2.0*pi*g.sig[l] : 2.0*pi*smax*std::pow(fachfr,double(l-g.nsig+1)));

    for(int l=0; l<K.nrow; ++l)
    fr[K.oaf+l] = float(std::pow(g.fmin*std::pow(xis,double(l)),11.0)*dia_C);

    // A 769 2: the row constants of seastate_source::dia_mp
    const int lr[8] = {K.isp1,K.isp1,K.isp,K.isp,K.ism1,K.ism1,K.ism,K.ism};
    for(int l=0; l<K.nrow; ++l)
    {
    const bool top = (l>=g.nsig);
    const double wc = top ? 0.0 : g.dsig[l]*g.dtheta;
    const double rsc = top ? 0.0 : 1.0/(2.0*pi*g.sig[l]);
    double c[8], h[8], sw = 0.0;

        for(int k=0; k<8; ++k)
        {
        const int ls = l + lr[k];
        const bool ok = (ls>=0 && ls<g.nsig);
        const double rs = ok ? 1.0/(2.0*pi*g.sig[ls]) : 0.0;
        c[k] = ok ? awg[k]*rs : 0.0;
        sw += ok ? c[k]*g.dsig[ls]*g.dtheta : 0.0;
        h[k] = (ok && !top) ? rs*g.dsig[ls]*g.dtheta/wc : 0.0;
        }

    const double cg2 = (sw>0.0 && !top) ? 2.0*rsc*wc/sw : 0.0;

        for(int k=0; k<8; ++k)
        {
        fr[K.omp+16*l+k] = float(cg2*c[k]);
        fr[K.omp+16*l+8+k] = float(h[k]);
        }
    fr[K.omp+16*K.nrow+l] = float(cg2);
    }

    // the tail of the moments, as factors of el dsig of the last frequency (seastate_source::moments)
    const double wl = g.dsig[g.nsig-1];
    K.tail_e = float(std::pow(smax,tail_p)*std::pow(se,1.0-tail_p)/(tail_p-1.0)/wl);
    K.tail_k = float(std::pow(smax,tail_p)*smax*std::pow(se,-tail_p)/tail_p/wl);
    K.grav4inv = float(1.0/(grav*grav*grav*grav));
    K.cs1 = 5.5f;
    K.cs2 = 0.833f;
    K.cs3 = -1.25f;
}

bool seastate_device::terms_supported(const seastate_source_param &sp, std::string &why)
{
    if(sp.vegetation>0)
    {
    why = "vegetation (A 754) is not on the device";
    return false;
    }

    return true;
}

// the constants of the other source terms (seastate_source's constructor and compute) and the tables: sig, dsig per
// frequency, cos and sin per direction
void seastate_device::terms_tables(const seastate_grid &g, const seastate_source_param &sp, bool mp, int width, void *Tv,
                                   std::vector<float> &tf)
{
    sdk_kern::sdt_par &T = *static_cast<sdk_kern::sdt_par*>(Tv);
    std::memset(&T,0,sizeof(T));
    T.nsig = g.nsig;
    T.ndir = g.ndir;
    T.nbin = g.nbin;
    T.width = width;
    T.wind = sp.wind ? 1 : 0;
    T.komen = (sp.komen && !sp.st4) ? 1 : 0;           // the input and whitecapping of Komen (not with ST4)
    T.st4 = sp.st4 ? 1 : 0;
    T.westh = sp.westh ? 1 : 0;
    T.wcn = sp.wc_newton ? 1 : 0;
    T.brkn = sp.brk_newton ? 1 : 0;
    T.brk = sp.breaking ? sp.breaking_model : 0;
    T.emax = sp.emax ? 1 : 0;
    T.fric = sp.friction ? 1 : 0;
    T.tri = (sp.triads && g.nsig>1) ? 1 : 0;
    T.mp = mp ? 1 : 0;
    T.lim1 = (sp.komen && sp.limiter>0.0 && sp.limiter_type==1) ? 1 : 0;
    T.dia = sp.dia ? 1 : 0;

    const double lnr = std::log(g.ratio), xis = g.ratio;
    T.tsm = int(std::log(0.5)/lnr);
    T.tsm1 = T.tsm-1;
    T.twm = float((std::pow(xis,T.tsm) - 0.5)/(std::pow(xis,T.tsm) - std::pow(xis,T.tsm1)));
    T.twm1 = 1.0f - T.twm;
    T.tsp = int(std::log(2.0)/lnr);
    T.tsp1 = T.tsp+1;
    T.twp = float((2.0 - std::pow(xis,T.tsp))/(std::pow(xis,T.tsp1) - std::pow(xis,T.tsp)));
    T.twp1 = 1.0f - T.twp;

    T.alin = float(sp.Alin);
    T.rho = float(1.28/1025.0);
    T.cds2 = float(sp.cds2);
    T.br = float(sp.br);
    T.alpha = float(sp.alpha);
    T.gamma = float(sp.gamma);
    T.nroel = float(sp.nroel);
    T.cb = float(sp.Cb);
    T.alphaEB = float(sp.alphaEB);
    T.cutfr = float(sp.cutfr);
    T.urcrit = float(sp.urcrit);
    T.urslim = float(sp.urslim);
    T.grav = float(grav);
    T.pi = float(pi);
    T.f0 = float(g.f[0]);
    T.dtheta = float(g.dtheta);

    // the sig^-4 tail of the moments (seastate_source::moments)
    const double smax = g.sig[g.nsig-1], se = smax*std::sqrt(g.ratio);
    const double pws = std::pow(smax,tail_p);
    T.te1 = float(pws*std::pow(se,1.0-tail_p)/(tail_p-1.0));
    T.te0 = float(pws*std::pow(se,-tail_p)/tail_p);
    T.te2 = float(pws*std::pow(se,2.0-tail_p)/(tail_p-2.0));
    T.tek = float(pws*smax*std::pow(se,-tail_p)/tail_p);

    T.osig = 0;
    T.odsig = g.nsig;
    T.ocos = 2*g.nsig;
    T.osin = 2*g.nsig + g.ndir;
    tf.assign(size_t(2*g.nsig + 2*g.ndir),0.0f);
    for(int l=0; l<g.nsig; ++l)
    {
    tf[T.osig+l] = float(g.sig[l]);
    tf[T.odsig+l] = float(g.dsig[l]);
    }
    for(int m=0; m<g.ndir; ++m)
    {
    tf[T.ocos+m] = float(g.costh[m]);
    tf[T.osin+m] = float(g.sinth[m]);
    }
}

// 0101: the constants and tables of ST4 (A 732 3, 4) for sds_wind, from seastate_st4::init on the grid (the parameters of
// SETWAVPHYS it adjusts, INIT_X0TAUHF, INIT_SDISS_ARDH, TABU_SWELLFT, INITGC)
void seastate_device::st4_tables(const seastate_grid &g, const seastate_source_param &sp, void *Sv, std::vector<float> &st)
{
    sdk_kern::sds_par &S = *static_cast<sdk_kern::sds_par*>(Sv);
    std::memset(&S,0,sizeof(S));
    seastate_st4 w;
    w.init(g,sp.st4p,grav);
    const seastate_st4_param &p = w.prm;
    const int ns = g.nsig, nd = g.ndir;

    S.nsig = ns;
    S.ndir = nd;
    S.nbin = g.nbin;
    S.gc = p.gc ? 1 : 0;
    S.normagam = p.normagam ? 1 : 0;
    S.shelter = (p.tauwshelter!=0.0) ? 1 : 0;
    S.swell = p.swell ? 1 : 0;
    S.tail = p.tail ? 1 : 0;
    S.capchnk = p.capchnk ? 1 : 0;
    S.maxit = p.maxit;
    S.nsat = w.nsat;
    S.nw = 2*w.nsat+1;
    S.nwgc = p.gc ? w.nwav_gc : 0;
    S.wind = sp.wind ? 1 : 0;
    S.wa = 0;
    S.wb = nd-1;
    S.full = g.periodic ? 1 : 0;
    S.satw = 0.0f;
    for(size_t i=0; i<w.satw.size(); ++i)
    S.satw = std::max(S.satw,float(w.satw[i]));
    S.betamax = float(p.betamax);
    S.zalp = float(p.zalp);
    S.alpha = float(p.alpha);
    S.alphamin = float(p.alphamin);
    S.chnkmin_u = float(p.chnkmin_u);
    S.tauwshelter = float(p.tauwshelter);
    S.swellf4 = float(p.swellf4);
    S.swellf7 = float(p.swellf7);
    S.z0rat = float(p.z0rat);
    S.z0tubmax = float(p.z0tubmax);
    S.tailfactor = float(p.tailfactor);
    S.tailfactor_pm = float(p.tailfactor_pm);
    S.rhoa = float(p.rhoa);
    S.rhow = float(p.rhow);
    S.nu = float(p.nu);
    S.sdsbr = float(p.sdsbr);
    S.ssdsc2 = float(p.ssdsc2);
    S.ssdsc4 = float(p.ssdsc4);
    S.ssdsc6 = float(p.ssdsc6);
    S.dthrn_a = float(p.dthrn_a);
    S.dthrn_u = float(p.dthrn_u);
    S.rn1_rn = float(p.rn1_rn);
    S.delta_theta_rn = float(p.delta_theta_rn);
    S.ang_gc_a = float(p.ang_gc_a);
    S.ang_gc_b = float(p.ang_gc_b);
    S.ang_gc_c = float(p.ang_gc_c);
    S.tol = float(p.tol);
    S.alphapmax = float(p.alphapmax);
    S.grav = float(w.grav);
    S.rnum = float(w.rnum);
    S.raorw = float(w.raorw);
    S.constn = float(w.constn);
    S.bmaxokap = float(w.bmaxokap);
    S.gamnconst = float(w.gamnconst);
    S.x0tauhf = float(w.x0tauhf);
    S.sqrtgosurft = float(w.sqrtgosurft);
    S.xlogkratiom1_gc = float(w.xlogkratiom1_gc);
    S.dtheta = float(g.dtheta);
    S.lratio = float(std::log(g.ratio));
    S.pi = float(pi);

    st.clear();
    S.ofr = int(st.size());
    for(int l=0; l<ns; ++l) st.push_back(float(g.sig[l]));
    for(int l=0; l<ns; ++l) st.push_back(float(g.f[l]));
    for(int l=0; l<ns; ++l) st.push_back(float(w.dfim[l]));
    for(int l=0; l<ns; ++l) st.push_back(float(w.rhowg[l]));
    S.odir = int(st.size());
    for(int m=0; m<nd; ++m) st.push_back(float(g.costh[m]));
    for(int m=0; m<nd; ++m) st.push_back(float(g.sinth[m]));
    S.osat = int(st.size());
    for(size_t i=0; i<w.satidx.size(); ++i) st.push_back(float(w.satidx[i]));
    for(size_t i=0; i<w.satw.size(); ++i) st.push_back(float(w.satw[i]));
    S.ogc = int(st.size());
    if(p.gc)
    {
    const std::vector<double> *v[10] = {&w.xk_gc,&w.xkm_gc,&w.omega_gc,&w.cm_gc,&w.omxkm3_gc,&w.c2osqrtvg_gc,
                                        &w.xkmsqrtvgoc2_gc,&w.om3gmkm_gc,&w.delkcc_gc_ns,&w.delkcc_omxkm3_gc};
    for(int a=0; a<10; ++a)
    for(int i=0; i<w.nwav_gc; ++i)
    st.push_back(float((*v[a])[size_t(i)]));
    }
    S.oswt = int(st.size());
    for(size_t i=0; i<w.swellft.size(); ++i) st.push_back(float(w.swellft[i]));
    S.ohf = int(st.size());
    for(int j=0; j<19; ++j) st.push_back(float(w.wtauhf[j]));
}
