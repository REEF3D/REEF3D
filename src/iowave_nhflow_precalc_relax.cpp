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

#include"iowave.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_rankprof.h"

void iowave::nhflow_precalc_relax(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    p->wavetime = p->simtime;
    
    if(!gen_built)
    {
    genzone4_build(p,pgc);
    gdist = 0;
    }

    // the columns of an open side of a coast: nhflow_lateral_targets sets their targets at the end, so the wave theory
    // is not evaluated there
    if(!lat_built)
    nhflow_lateral_build(p,d,pgc);

    auto lateral = [&]() { return lat_on && lat_col[IJ]>=0; };
    
    // the evaluation spread over the ranks (iowave_gendist.cpp); the cost of a column: eta and u, v, w at
    // its active cells
    if(gdist==0 && p->B98==2)
    {
        std::vector<double> w(gen_i.size());
        for(size_t q=0; q<gen_i.size(); ++q)
        {
            i = gen_i[q];
            j = gen_j[q];
            
            int nc=0;
            KLOOP
            PCHECK
            ++nc;
            
            w[q] = lateral() ? 0.01 : 1.0 + double(nc);
        }

        // the probe: as below for column q
        const bool zs = zones.has_sources();
        gdist_build(p,pgc,w,[&](int q)
        {
            i = gen_i[q];
            j = gen_j[q];

            if(zs)
            select_sources(gen_src[q]);

            PSLICECHECK4
            wave_eta_c(p,pgc,q);

            KLOOP
            PCHECK
            {
            double uw,vw,ww;
            wave_uvw_c(p,pgc,q,p->ZSP[IJK]-p->phimean,uw,vw,ww);
            }

            if(zs)
            select_sources(nullptr);
        });
    }
    
    if(gdist==1 && p->B98==2)
    {
    nhflow_precalc_relax_dist(p,d,pgc);
    nhflow_lateral_targets(p,d,pgc);
    return;
    }
    
    const bool zsel = zones.has_sources();
    
    double tp0 = pgc->timer();
    long ncol = 0;
    
// ETA (SLICELOOP4 order)
    if(p->B98==2)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        if(lateral())
        continue;

        if(zsel)
        select_sources(gen_src[q]);

        PSLICECHECK4
        {
        eta(i,j) = wave_eta_c(p,pgc,int(q));
        ++ncol;
        }
    }
    
    if(zsel)
    select_sources(nullptr);
    
    double tp1 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::theory_eta] += tp1-tp0;
    
    pgc->gcsl_start4(p,eta,50);
    
    tp0 = pgc->timer();
    
// U, V, W in one pass over the generation-zone cells (LOOP order), with the
// three velocities of a cell from one evaluation of the phase and depth
// functions. uval/vval/wval share one count sequence.
    count=0;
    
    if(p->B98==2)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        if(lateral())
        {
            KLOOP
            PCHECK
            ++count;

            continue;
        }

        const double hval = eta(i,j) + d->depth(i,j);

        if(zsel)
        select_sources(gen_src[q]);
        
        KLOOP
        PCHECK
        {
            z=p->ZSP[IJK]-p->phimean;
            
            double uw,vw,ww;
            wave_uvw_c(p,pgc,int(q),z,uw,vw,ww);
            
            uval[count] = uw + p->Ui;
            UHval[count] = hval*uval[count];
            
            if(p->j_dir==1 && v_switch==1)
            {
            vval[count] = vw;
            VHval[count] = hval*vval[count];
            }
            
            if(w_switch==1)
            {
            wval[count] = ww;
            WHval[count] = hval*wval[count];
            }
            
            ++count;
        }
    }
    
    if(zsel)
    select_sources(nullptr);
    
    tp1 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::theory_uvw] += tp1-tp0;
    nhflow_rankprof::cols = ncol;
    nhflow_rankprof::cells = count;

    nhflow_lateral_targets(p,d,pgc);
}
    

// the evaluation spread over the ranks: each rank sends per generation-zone column whether eta is needed
// (PSLICECHECK4) and the levels z of its active cells (KLOOP PCHECK, z = ZSP - phimean as above), the
// evaluators compute eta and u, v, w (as nhflow_precalc_relax: first eta of all their columns, then the
// velocities, each rank's columns in its order) and send them back; the column's rank fills eta, exchanges
// it (gcsl_start4) and forms uval, UHval, ... in the count order of nhflow_precalc_relax. Bit for bit the
// values of the evaluation by the column's rank.
void iowave::nhflow_precalc_relax_dist(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const int P = p->mpi_size;
    const bool zsel = zones.has_sources();
    
    double tx0 = pgc->timer();
    
    // to the evaluators: per column [eta needed, m, z_1..z_m]; the values come back as [eta, u v w per cell]
    gd_sbuf.clear();
    gd_scnt.assign(P,0);
    size_t m=0, off=0;
    long ncol=0, ncell=0;
    for(int e=0; e<P; ++e)
    for(int c=0; c<gsp.send_cnt[e]; ++c, ++m)
    {
        const int q = gsp.send[m];
        i = gen_i[q];
        j = gen_j[q];
        
        const bool lc = lat_on && lat_col[IJ]>=0;     // set by nhflow_lateral_targets
        const bool act = p->flagslice4[IJ]>0 && !lc;
        ncol += act ? 1 : 0;
        gd_sbuf.push_back(act ? 1.0 : 0.0);
        
        const size_t at = gd_sbuf.size();
        gd_sbuf.push_back(0.0);
        
        int nc=0;
        if(!lc)
        KLOOP
        PCHECK
        {
        gd_sbuf.push_back(p->ZSP[IJK]-p->phimean);
        ++nc;
        }
        gd_sbuf[at] = double(nc);
        ncell += nc;
        
        gd_scnt[e] += 2 + nc;
        gd_off[q] = int(off);
        off += 1 + 3*size_t(nc);
    }
    
    gsp.exchange(gd_sbuf,gd_scnt,gd_rbuf,gd_rcnt);
    
    double tx1 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::exchange] += tx1-tx0;
    
    // my share: the columns in the order received, first eta of all, then u, v, w
    const int nev = int(gd_src.size());
    std::vector<size_t> fo(nev);
    std::vector<int> back_cnt(P,0);
    size_t k0=0, nb=0;
    int k=0;
    for(int r=0; r<P; ++r)
    {
        const size_t end = k0 + size_t(gd_rcnt[r]);
        while(k0<end)
        {
            fo[k] = k0;
            const int nc = int(gd_rbuf[k0+1]);
            back_cnt[r] += 1 + 3*nc;
            nb += 1 + 3*size_t(nc);
            k0 += 2 + size_t(nc);
            ++k;
        }
    }
    
    std::vector<double> val(nb,0.0);
    std::vector<size_t> bo(nev);
    nb=0;
    for(k=0; k<nev; ++k)
    {
        bo[k] = nb;
        nb += 1 + 3*size_t(gd_rbuf[fo[k]+1]);
    }
    
    double tp0 = pgc->timer();
    
    for(k=0; k<nev; ++k)
    {
        if(zsel)
        select_sources(gd_src[k]);
        
        if(gd_rbuf[fo[k]]>0.5)
        val[bo[k]] = wave_eta_c(p,pgc,k);
    }
    
    if(zsel)
    select_sources(nullptr);
    
    double tp1 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::theory_eta] += tp1-tp0;
    
    long evc=0;
    for(k=0; k<nev; ++k)
    {
        if(zsel)
        select_sources(gd_src[k]);
        
        const int nc = int(gd_rbuf[fo[k]+1]);
        for(int c=0; c<nc; ++c)
        {
            double uw,vw,ww;
            wave_uvw_c(p,pgc,k,gd_rbuf[fo[k]+2+size_t(c)],uw,vw,ww);
            
            val[bo[k]+1+3*size_t(c)]   = uw;
            val[bo[k]+1+3*size_t(c)+1] = vw;
            val[bo[k]+1+3*size_t(c)+2] = ww;
        }
        evc += nc;
    }
    
    if(zsel)
    select_sources(nullptr);
    
    tp0 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::theory_uvw] += tp0-tp1;
    nhflow_rankprof::ev_cells = evc;
    
    // back to the columns' ranks
    gsp.exchange(val,back_cnt,gd_rbuf,gd_rcnt);
    
    // eta (SLICELOOP4 order)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        if(lat_on && lat_col[IJ]>=0)
        continue;

        PSLICECHECK4
        eta(i,j) = gd_rbuf[size_t(gd_off[q])];
    }
    
    pgc->gcsl_start4(p,eta,50);
    
    // U, V, W (LOOP order, the count sequence of nhflow_precalc_relax)
    count=0;
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        if(lat_on && lat_col[IJ]>=0)
        {
            KLOOP
            PCHECK
            ++count;

            continue;
        }

        const double hval = eta(i,j) + d->depth(i,j);
        const double *b = gd_rbuf.data() + size_t(gd_off[q]) + 1;
        
        KLOOP
        PCHECK
        {
            uval[count] = b[0] + p->Ui;
            UHval[count] = hval*uval[count];
            
            if(p->j_dir==1 && v_switch==1)
            {
            vval[count] = b[1];
            VHval[count] = hval*vval[count];
            }
            
            if(w_switch==1)
            {
            wval[count] = b[2];
            WHval[count] = hval*wval[count];
            }
            
            b += 3;
            ++count;
        }
    }
    
    nhflow_rankprof::t[nhflow_rankprof::exchange] += pgc->timer()-tp0;
    nhflow_rankprof::cols = ncol;
    nhflow_rankprof::cells = ncell;
}
