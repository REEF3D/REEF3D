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
#include"fdm2D.h"
#include"ghostcell.h"
#include"nhflow_rankprof.h"
#include<map>
#include<utility>

void iowave::wavegen_2D_precalc(lexer *p, fdm2D *b, ghostcell *pgc)
{
    starttime=pgc->timer();
    p->wavetime = p->simtime;
    
    // tidal / current background (B 510-514), waves on it (B 530), edge mass balance (B 529)
    sflow_bg_update(p,b,pgc);
    
    // only relaxation generation (B 98 2) uses the precalc values
    if(p->B98!=2)
    {
    p->wavecalctime+=pgc->timer()-starttime;
    return;
    }
    
    double u_val,v_val,w_val;
    double deltaz;
    
    // generation-zone columns, registered for the cached evaluation (iowave_dist.cpp); only these
    // are evaluated. Zone sources (B 524) per column.
    if(!gen_built)
    {
    genzone4_build(p,pgc);
    gdist = 0;
    }

    // the evaluation spread over the ranks (iowave_gendist.cpp); the cost of a column: eta and the
    // velocities at B 160 + 1 levels (+1 with A 220 4)
    if(gdist==0)
    {
        const bool uvw = u_switch==1 || v_switch==1 || w_switch==1;
        const double nl = uvw ? double(p->B160 + 1 + (p->A220==4 ? 1 : 0)) : 0.0;

        // the probe: as below for column q (on the levels of the present eta)
        const bool zs = zones.has_sources();
        gdist_build(p,pgc,std::vector<double>(gen_i.size(),1.0+nl),[&](int q)
        {
            i = gen_i[q];
            j = gen_j[q];

            if(zs)
            select_sources(gen_src[q]);

            PSLICECHECK4
            {
            if(h_switch==1)
            wave_eta_c(p,pgc,q);

                if(uvw)
                {
                const double dz = (eta(i,j) + p->wd - b->bed(i,j))/(double(p->B160));
                double zq = b->bed(i,j) - p->wd;
                for(int qn=0;qn<=p->B160;++qn)
                {
                double uw, vw, wq;
                wave_uvw_c(p,pgc,q,zq,uw,vw,wq);
                zq+=dz;
                }
                }
            }

            if(zs)
            select_sources(nullptr);
        });
    }

    // the same time on the same grid and bed as the last evaluation: the values are still those
    {
    bool same = (pc2D_p==p && pc2D_time==p->simtime && pc2D_bed.size()==gen_i.size());

        if(same)
        for(size_t q=0; q<gen_i.size(); ++q)
        if(pc2D_bed[q]!=b->bed(gen_i[q],gen_j[q]))
        {
        same=false;
        break;
        }

        // spread: collective; the ranks whose values are still those ask for nothing
        if(gdist==1)
        {
            if(pgc->globalimax(same ? 0 : 1)>0)
            sflow_precalc_relax_dist(p,b,pgc,!same);

            p->wavecalctime+=pgc->timer()-starttime;
            nhflow_rankprof::t[nhflow_rankprof::precalc] += pgc->timer()-starttime;
            return;
        }

        if(same)
        {
        p->wavecalctime+=pgc->timer()-starttime;
        return;
        }
    }
    
    const bool zsel = zones.has_sources();

    double tp0 = pgc->timer();
    long ncol = 0;

    gen_rep_build(p,b);
    const bool rep = !gen_rep.empty();

    if(p->B98==2 && h_switch==1)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];
        
        if(zsel)
        select_sources(gen_src[q]);
        
        PSLICECHECK4
        {
            if(rep && gen_rep[q]!=int(q))
            {
            eta(i,j) = eta(gen_i[gen_rep[q]],gen_j[gen_rep[q]]);
            continue;
            }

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
    nhflow_rankprof::t[nhflow_rankprof::precalc_wait] += tp0-tp1;
    
    // depth-averaged wave velocities at the cell centres (cell-centred HLL SFLOW), the count
    // sequence of the relaxation functions (SLICELOOP4 order, zone columns)
    const bool uv = p->B98==2 && (u_switch==1 || v_switch==1);
    const bool ww = p->B98==2 && w_switch==1;
    int cuv=0, cw=0;
    
    if(uv || ww)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];
        
        PSLICECHECK4
        {
            // the values of the first column with the same wave and bed
            if(rep && gen_rep[q]!=int(q))
            {
            const int r = gen_rep[q];

                if(uv)
                {
                uval[cuv] = gen_rep_u[r];
                vval[cuv] = gen_rep_v[r];
                ++cuv;
                }

                if(ww)
                {
                wval[cw] = gen_rep_w[r];
                ++cw;
                }

            continue;
            }

        if(zsel)
        select_sources(gen_src[q]);
        
        // with a background (B 523) the column reaches up to its level
        const int bgi = bg_on ? gen_bg(p) : -1;
        const double ebg = bgi>=0 ? bgs.eta(bgi,p->XP[IP],p->YP[JP]) : 0.0;
        
        deltaz = (ebg + eta(i,j) + p->wd - b->bed(i,j))/(double(p->B160));
        u_val=0.0;
        v_val=0.0;
        w_val=0.0;
        // the levels of the depth average start at the bed (at -p->wd only for a bed at z = 0)
        z = b->bed(i,j) - p->wd;
        
        for(int qn=0;qn<=p->B160;++qn)
        {
        double uw, vw, wq;
        wave_uvw_c(p,pgc,int(q),z,uw,vw,wq);
        u_val += uw;
        if(p->j_dir==1)
        v_val += vw;
        w_val += wq;
        z+=deltaz;
        }
        
        u_val/=double(p->B160+1);
        v_val/=double(p->B160+1);
        w_val/=double(p->B160+1);
        
        // Boussinesq (A 220 4): velocity at the reference level z_a
        if(p->A220==4)
        {
        double uw, vw, wq;
        z = -0.53*(p->wd - b->bed(i,j)) + 0.47*eta(i,j);
        wave_uvw_c(p,pgc,int(q),z,uw,vw,wq);
        u_val = uw;
        v_val = (p->j_dir==1)?vw:0.0;
        }
        
            if(rep)
            {
            gen_rep_u[q] = u_val;
            gen_rep_v[q] = v_val;
            gen_rep_w[q] = w_val;
            }

        if(uv)
        {
        uval[cuv] = u_val;
        vval[cuv] = v_val;
        ++cuv;
        }
        
        if(ww)
        {
        wval[cw] = w_val;
        ++cw;
        }
        }
    }
    
    if(zsel)
    select_sources(nullptr);

    tp1 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::theory_uvw] += tp1-tp0;
    nhflow_rankprof::cols = ncol;
    nhflow_rankprof::cells = long(cuv>cw ? cuv : cw)*long(p->B160 + 1 + (p->A220==4 ? 1 : 0));

    pc2D_p = p;
    pc2D_time = p->simtime;
    pc2D_bed.resize(gen_i.size());
    for(size_t q=0; q<gen_i.size(); ++q)
    pc2D_bed[q] = b->bed(gen_i[q],gen_j[q]);

    p->wavecalctime+=pgc->timer()-starttime;
    nhflow_rankprof::t[nhflow_rankprof::precalc] += pgc->timer()-starttime;
}

// The columns of the generation zone with the same wave and bed: a plane wave (B 92 1-11: a function of xgen alone) along
// a grid direction has the same values in all columns across it.  Only without a background (B 523), zone sources (B 524)
// and additional sources (B 500).  Built again when the bed at the columns changes.
void iowave::gen_rep_build(lexer *p, fdm2D *b)
{
    const size_t n = gen_i.size();

    bool plane = p->B92>=1 && p->B92<=11 && h_switch==1 && !bg_on && !zones.has_sources();
    {
    int id, type;
    double rot;
        if(wave_nsources()!=1 || wave_source_lib(0,id,type,rot)==nullptr)
        plane = false;
    }

    if(!plane || n==0)
    {
    gen_rep.clear();
    return;
    }

    // the bed of the last evaluation: pc2D_bed
    bool same = gen_rep.size()==n && pc2D_bed.size()==n;
    for(size_t q=0; same && q<n; ++q)
    same = pc2D_bed[q]==b->bed(gen_i[q],gen_j[q]);

    if(same)
    return;

    gen_rep.assign(n,-1);
    gen_rep_u.assign(n,0.0);
    gen_rep_v.assign(n,0.0);
    gen_rep_w.assign(n,0.0);

    std::map<std::pair<double,double>,int> first;
    size_t m = 0, act = 0;

    for(size_t q=0; q<n; ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        gen_rep[q] = int(q);

        if(p->flagslice4[IJ]<=0)
        continue;

        ++act;
        const auto e = first.insert(std::make_pair(std::make_pair(xgen(p),b->bed(i,j)),int(q)));
        gen_rep[q] = e.first->second;
        m += e.second ? 1 : 0;
    }

    // hardly any column is a copy of another (an oblique wave)
    if(10*m>9*act)
    for(size_t q=0; q<n; ++q)
    gen_rep[q] = int(q);
}

// the evaluation spread over the ranks. Per generation-zone column the rank sends whether it needs it (the
// active columns, PSLICECHECK4, of a rank whose values are not still those of the last call), the level of the
// background (B 523) and the bed at the column, and its present eta (the levels when h_switch is 0). The
// evaluators compute, as wavegen_2D_precalc does, first eta of all their columns, then the depth-averaged
// u, v, w at the B 160 + 1 levels (from that eta, the background and the bed, in the same arithmetic; with
// A 220 4 the velocity at the reference level), each rank's columns in its order, and send eta, u, v, w back.
// eta of an interior column is not changed by the halo exchange that follows it in wavegen_2D_precalc, so
// the levels are those of the local evaluation: bit for bit.
void iowave::sflow_precalc_relax_dist(lexer *p, fdm2D *b, ghostcell *pgc, bool need)
{
    const int P = p->mpi_size;
    const bool zsel = zones.has_sources();
    const bool uv = u_switch==1 || v_switch==1;
    const bool ww = w_switch==1;

    double tx0 = pgc->timer();

    // to the evaluators: per column [needed, background level, bed, eta]
    gd_sbuf.clear();
    gd_scnt.assign(P,0);
    size_t m=0;
    long ncol=0;
    for(int e=0; e<P; ++e)
    for(int c=0; c<gsp.send_cnt[e]; ++c, ++m)
    {
        const int q = gsp.send[m];
        i = gen_i[q];
        j = gen_j[q];

        const bool act = need && p->flagslice4[IJ]>0;

        double ebg = 0.0;
        if(act && bg_on)
        {
        const int bgi = gen_bg(p);
        ebg = bgi>=0 ? bgs.eta(bgi,p->XP[IP],p->YP[JP]) : 0.0;
        }

        gd_sbuf.push_back(act ? 1.0 : 0.0);
        gd_sbuf.push_back(ebg);
        gd_sbuf.push_back(b->bed(i,j));
        gd_sbuf.push_back(eta(i,j));
        gd_scnt[e] += 4;
        ncol += act ? 1 : 0;
    }

    gsp.exchange(gd_sbuf,gd_scnt,gd_rbuf,gd_rcnt);

    double tx1 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::exchange] += tx1-tx0;

    // my share: eta of all my columns, then the velocities
    const int nev = int(gd_src.size());
    std::vector<double> val(4*size_t(nev),0.0);

    for(int k=0; k<nev; ++k)
    {
        const double *r = &gd_rbuf[4*size_t(k)];

        if(zsel)
        select_sources(gd_src[k]);

        if(r[0]>0.5 && h_switch==1)
        val[4*size_t(k)] = wave_eta_c(p,pgc,k);
        else
        val[4*size_t(k)] = r[3];
    }

    if(zsel)
    select_sources(nullptr);

    double tp1 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::theory_eta] += tp1-tx1;

    long evc=0;
    if(uv || ww)
    for(int k=0; k<nev; ++k)
    {
        const double *r = &gd_rbuf[4*size_t(k)];

        if(r[0]<0.5)
        continue;

        if(zsel)
        select_sources(gd_src[k]);

        const double ebg = r[1];
        const double bed = r[2];
        const double et = val[4*size_t(k)];

        const double deltaz = (ebg + et + p->wd - bed)/(double(p->B160));
        double u_val=0.0;
        double v_val=0.0;
        double w_val=0.0;
        double zq = bed - p->wd;

        for(int qn=0;qn<=p->B160;++qn)
        {
        double uw, vw, wq;
        wave_uvw_c(p,pgc,k,zq,uw,vw,wq);
        u_val += uw;
        if(p->j_dir==1)
        v_val += vw;
        w_val += wq;
        zq+=deltaz;
        }

        u_val/=double(p->B160+1);
        v_val/=double(p->B160+1);
        w_val/=double(p->B160+1);
        evc += p->B160+1;

        // Boussinesq (A 220 4): velocity at the reference level z_a
        if(p->A220==4)
        {
        double uw, vw, wq;
        zq = -0.53*(p->wd - bed) + 0.47*et;
        wave_uvw_c(p,pgc,k,zq,uw,vw,wq);
        u_val = uw;
        v_val = (p->j_dir==1)?vw:0.0;
        ++evc;
        }

        val[4*size_t(k)+1] = u_val;
        val[4*size_t(k)+2] = v_val;
        val[4*size_t(k)+3] = w_val;
    }

    if(zsel)
    select_sources(nullptr);

    double tp2 = pgc->timer();
    nhflow_rankprof::t[nhflow_rankprof::theory_uvw] += tp2-tp1;
    nhflow_rankprof::ev_cells = evc;

    // back: four values per column
    gsp.exchange(val,gd_rcnt,gd_rbuf,gd_scnt);

    // eta, the halo exchange (every rank: a rank called here when any needed it), the velocities in the
    // count sequence of the relaxation functions
    if(need && h_switch==1)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        PSLICECHECK4
        eta(i,j) = gd_rbuf[4*size_t(gsp.pos[q])];
    }

    pgc->gcsl_start4(p,eta,50);

    int cuv=0, cw=0;
    if(need && (uv || ww))
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        PSLICECHECK4
        {
        const double *r = &gd_rbuf[4*size_t(gsp.pos[q])];

            if(uv)
            {
            uval[cuv] = r[1];
            vval[cuv] = r[2];
            ++cuv;
            }

            if(ww)
            {
            wval[cw] = r[3];
            ++cw;
            }
        }
    }

    pc2D_p = p;
    pc2D_time = p->simtime;
    pc2D_bed.resize(gen_i.size());
    for(size_t q=0; q<gen_i.size(); ++q)
    pc2D_bed[q] = b->bed(gen_i[q],gen_j[q]);

    nhflow_rankprof::t[nhflow_rankprof::exchange] += pgc->timer()-tp2;
    nhflow_rankprof::cols = ncol;
    nhflow_rankprof::cells = long(cuv>cw ? cuv : cw)*long(p->B160 + 1 + (p->A220==4 ? 1 : 0));
}
