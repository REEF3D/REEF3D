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

#include"nhflow_device.h"
#include"nhflow_device_kernels.h"
#include"nhflow_momentum_SI.h"
#include"nhflow_tracer_SI.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include<cmath>
#include<cstring>

//  NHFLOW on a device (N 60), the semi-implicit step: the tracers (A 600) and the density (A 620) with the kernels of
//  nhflow_device_kernels_tr.h, as nhflow_momentum_SI::tracer_step (one grid), density, baroclinic and the stratified mixing of
//  eddy_algebraic (A 623).  The tracers stay on the device; the host gets the number of substeps (one wait per tracer step),
//  the sums of the log and the gauges after every step, the fields at the output (pull).

namespace
{
    // the Thatcher-Harleman state and the initialisation flag of the CPU object (its checkpoint fields)
    struct tr_state
    {
        double *thc[2] = {nullptr,nullptr};
        double *tht = nullptr;
    };

    tr_state tr_fields(nhflow_tracer_SI *t)
    {
        tr_state s;
        t->ckpt_fields([&](const char *name, char, double *v)
        {
            if(std::strcmp(name,"trc_thc0")==0) s.thc[0] = v;
            if(std::strcmp(name,"trc_thc1")==0) s.thc[1] = v;
            if(std::strcmp(name,"trc_tht")==0) s.tht = v;
        });
        return s;
    }
}

// the density the RO of the device is relative to (single precision rho0, else 0)
double nhflow_device::tr_ro0(lexer *p) const
{
    return bits==32 ? p->A621_rho0 : 0.0;
}

bool nhflow_device::tr_kv(lexer *p)
{
    return p->A623>0 && p->A560==0 && (p->A547_c>0.0 || p->A547_nu0>0.0);
}

nhf_host_par nhflow_device::tr_par(lexer *p, const nhf_host_par &H, int phase)
{
    nhf_host_par K = H;
    int *a = K.a;
    const bool den = p->A620>0;

    a[0]=offF[NA_TRC0]; a[1]=offF[NA_TRC1]; a[2]=offF[NA_TRCO0]; a[3]=offF[NA_TRCO1]; a[4]=offF[NA_TRCX0]; a[5]=offF[NA_TRCX1];
    a[6]=offF[NA_TRFX0]; a[7]=offF[NA_TRFX1]; a[8]=offF[NA_TRFY0]; a[9]=offF[NA_TRFY1];
    a[10]=offF[phase==0 ? NA_STX : NA_TRTX]; a[11]=offF[phase==0 ? NA_STY : NA_TRTY];
    a[12]=offF[NA_TRWN0]; a[13]=offF[NA_TRWN1]; a[14]=offF[NA_TRWL0]; a[15]=offF[NA_TRWL1]; a[16]=offF[NA_TROM];
    a[17]=offF[NA_TRBV]; a[18]=offF[NA_SGE]; a[19]=offF[NA_SBN]; a[20]=offI[NI_SBW]; a[21]=offI[NI_TRF]; a[22]=offB[NB_FS4];
    a[23]=offF[NA_TRMN0]; a[24]=offF[NA_TRMN1]; a[25]=offF[NA_TRMX0]; a[26]=offF[NA_TRMX1]; a[27]=offF[NA_EV];
    a[28]=tr_kv(p) ? int(offF[NA_TRKV]) : -1; a[29]=offF[NA_DZN]; a[30]=offF[NA_ZP]; a[31]=offF[NA_SHX]; a[32]=offF[NA_SHY];
    a[33]=offF[NA_TRTH]; a[34]=offF[NA_TRTC0]; a[35]=offF[NA_TRTC1]; a[36]=offF[NA_TRRED]; a[37]=offF[NA_SWL0]; a[38]=offF[NA_WL];
    a[39]=offF[NA_SQXN]; a[40]=offF[NA_SQYN]; a[41]=offF[NA_TRRO]; a[42]=offF[NA_TRBFX]; a[43]=offF[NA_TRBFY];
    a[44]=offF[NA_TRBX]; a[45]=offF[NA_TRBY]; a[46]=offF[NA_TRZB]; a[47]=offF[NA_U]; a[48]=offF[NA_V]; a[49]=offF[NA_TRN2];
    a[50]=offF[NA_TRSV0]; a[51]=offF[NA_TRSV1]; a[52]=offF[NA_TRBIN]; a[53]=offF[NA_TRCLP]; a[54]=offF[NA_TRVIO];
    a[55]=offF[NA_TRST]; a[56]=offF[NA_TRGV]; a[57]=offI[NI_TRG]; a[58]=offB[NB_FSN]; a[59]=offI[NI_TRC];
    a[60]=int(tr_mask); a[61]=int(tr_own);   // the multi-block grid: the fluid mask, the own cells (-1: the single grid)

    int *t = K.ti;
    t[0] = p->A609;
    t[1] = p->A613>0 ? p->A613 : (den ? 2 : 1);
    t[2] = tnt;
    t[3] = p->A620;
    t[4] = p->A622;
    t[5] = phase;
    t[6] = int(tgcell.size());
    t[7] = int(sbw);
    t[8] = bits==32 ? 1 : 0;
    t[9] = stl ? int(offF[NA_TLWD]) : -1;     // the wall sides of the cells (baroclinic, nhk_tbcc)

    double *r = K.r;
    r[0] = p->A621_rho0; r[1] = p->A621_alpha; r[2] = p->A621_beta; r[3] = p->A621_t0; r[4] = p->A621_s0;
    r[5] = p->A604;
    r[6] = p->A605_sig>0.0 ? p->A605_sig : 1.0;
    r[7] = p->A605_k0;
    r[8] = p->A606_s; r[9] = p->A606_t; r[10] = p->A607_s; r[11] = p->A607_t; r[12] = p->A608;
    r[13] = 0.0;
    r[14] = phase==0 ? 1.0 : 1.0-p->A535;
    r[18] = p->A625_am; r[19] = p->A625_pm; r[20] = p->A625_ah; r[21] = p->A625_ph;
    r[22] = p->A535;
    r[23] = M_PI;
    r[24] = 0.2; r[25] = 1.0/12.0; r[26] = 0.9;
    r[27] = bits==32 ? 4.0e-7 : 1.0e-9;          // the tolerance of the bounds (single precision: a few round-offs)
    r[28] = 1.0e-12; r[29] = 1.0e-6; r[30] = 1.0e-14; r[31] = 1.0e-3;
    r[50] = 1.0e-8; r[51] = 1.0e-8;   // the noise floors of Ri, N^2 and S^2 (as nhflow_ri)
    r[32] = 1.0e-30;
    const double un[15] = {999.842594, 6.793952e-2, -9.095290e-3, 1.001685e-4, -1.120083e-6, 6.536332e-9,
                           8.24493e-1, -4.0899e-3, 7.6438e-5, -8.2467e-7, 5.3875e-9,
                           -5.72466e-3, 1.0227e-4, -1.6546e-6,
                           4.8314e-4};
    for(int m=0; m<15; ++m)
    r[33+m] = un[m];

    // single precision: the density arrays relative to rho0 (the anomaly keeps its digits; double: as the CPU)
    r[48] = bits==32 ? p->A621_rho0 : 0.0;
    r[49] = p->A621_rho0 - r[48];
    r[33] = un[0] - r[48];

    return K;
}

// the tracers of the CPU object (initial values, the state of a checkpoint), the static arrays
void nhflow_device::tr_attach(lexer *p, fdm_nhf *d)
{
    if(p->A600<=0 || si==nullptr || si->ptrc==nullptr)
    return;

    nhflow_tracer_SI *t = si->ptrc;
    tnt = t->nt;

    // the initial values before the first step (or those of the checkpoint), as the first prepare of the CPU
    t->ensure_ini(p,d);

    // the face of a slice: its boundary face (the face list of the step, NI_SBW)
    {
        int *f = I + offI[NI_TRF];
        for(long q=0; q<2*NS; ++q)
        f[q] = -1;

        const int *L = I + offI[NI_SBW];
        for(long e=0; e<sbw; ++e)
        {
        const long q = long(L[10*e]-p->imin)*p->jmax + (L[10*e+1]-p->jmin);
        f[(L[10*e+2]==1 ? 0 : NS) + q] = int(e);
        }

        // the boundary cells, their faces in the order of the list (the boundary values per cell: a corner cell has two)
        std::vector<long> cq;
        std::vector<std::vector<int>> cfs;
        for(long e=0; e<sbw; ++e)
        {
            const long q = long(L[10*e+3]-p->imin)*p->jmax + (L[10*e+4]-p->jmin);
            long w = -1;
            for(size_t r=0; r<cq.size(); ++r)
            if(cq[r]==q)
            w = long(r);

            if(w<0)
            {
            cq.push_back(q);
            cfs.push_back(std::vector<int>());
            w = long(cq.size())-1;
            }

            cfs[w].push_back(int(e));
        }

        tbc = long(cq.size());
        int *c = I + offI[NI_TRC];
        for(long r=0; r<tbc; ++r)
        {
        c[5*r] = int(cfs[r].size());
        for(int m=0; m<4; ++m)
        c[5*r+1+m] = m<int(cfs[r].size()) ? cfs[r][m] : 0;
        }
    }

    // the bed of the density (single precision: above the still water level)
    {
        std::vector<double> z(NS);
        for(long q=0; q<NS; ++q)
        z[q] = bits==64 ? d->bed.V[q] : d->bed.V[q] - p->wd;
        if(bits==64) put<double>(NA_TRZB,z.data(),NS); else put<float>(NA_TRZB,z.data(),NS);

        const int mg = p->marge;
        if(bits==64) put<double>(NA_ZP,p->ZP,p->knoz+1+4*mg); else put<float>(NA_ZP,p->ZP,p->knoz+1+4*mg);
    }

    // the gauges P 51: the nearest cell (static)
    tgcell.clear();
    tgdist.clear();
    if(p->P51>0)
    t->gauge_find(p,[](int,int){ return true; },tgdist,tgcell);

    {
        int *g = I + offI[NI_TRG];
        for(size_t m=0; m<tgcell.size(); ++m)
        g[m] = tgcell[m];
    }

    tr_push(p,d);
}

// the tracers, their Thatcher-Harleman state and the baroclinic faces of the step before to the device (the attach, the
// check mode)
void nhflow_device::tr_push(lexer *p, fdm_nhf *d)
{
    if(tnt==0)
    return;

    auto put3 = [&](int a, const double *v){ if(bits==64) put<double>(a,v,N); else put<float>(a,v,N); };

    put3(NA_TRC0,d->SALT);
    if(tnt>1)
    put3(NA_TRC1,d->TEMP);

    const tr_state s = tr_fields(si->ptrc);
    put3(NA_TRTC0,s.thc[0]);
    if(tnt>1)
    put3(NA_TRTC1,s.thc[1]);
    put3(NA_TRTH,s.tht);

    if(p->A620>0)
    {
    put3(NA_TRBFX,si->BFx);
    put3(NA_TRBFY,si->BFy);
    put3(NA_TRBX,si->Bx);
    put3(NA_TRBY,si->By);
    std::vector<double> ro(d->RO,d->RO+N);
    for(double &x : ro)
    x -= tr_ro0(p);
    put3(NA_TRRO,ro.data());
    }
}

// the device to the CPU arrays (the output, the checkpoints)
void nhflow_device::tr_pull(lexer *p, fdm_nhf *d)
{
    if(tnt==0)
    return;

    auto get3 = [&](int a, double *v){ if(bits==64) get<double>(a,v,N); else get<float>(a,v,N); };

    get3(NA_TRC0,d->SALT);
    if(tnt>1)
    get3(NA_TRC1,d->TEMP);

    const tr_state s = tr_fields(si->ptrc);
    get3(NA_TRTC0,s.thc[0]);
    if(tnt>1)
    get3(NA_TRTC1,s.thc[1]);
    get3(NA_TRTH,s.tht);

    if(p->A620>0)
    {
    get3(NA_TRRO,d->RO);
    for(long q=0; q<N; ++q)
    d->RO[q] += tr_ro0(p);
    }
}

// A 623: N^2 of the cells before the eddy viscosity (nhflow_n2)
void nhflow_device::tr_n2(lexer *p, const nhf_host_par &H)
{
    nhf_host_par K = tr_par(p,H,0);
    cells(K,p->imin,p->imin+p->imax,p->jmin,p->jmin+p->jmax,0,1);
    run(NHK_tn2,K);
}

// the tracer step (nhflow_momentum_SI::tracer_step): phase 0 with the transport of the step after the momentum, phase 1 the
// predictor of the density with the old part of the transport (the caller saves and restores the tracers)
void nhflow_device::tr_step(lexer *p, const nhf_host_par &H, int phase)
{
    nhf_host_par K = tr_par(p,H,phase);

    tr_prep(p,K,phase);

    const double rmax = tr_ratio(p);
    const int ns = nhflow_tracer_SI::substeps(p,rmax);

    if(phase==0)
    {
    trmax = rmax;
    tnsub = ns;
    }

    for(int s=0; s<ns; ++s)
    {
    tr_flush(p,K,s,ns);
    tr_sub(p,K,s,ns);
    }

    tr_fin(p,K,phase);
}

// the step before the substeps: the predictor of the transport, the depths, omega, the boundary values, the ratios
void nhflow_device::tr_prep(lexer *p, const nhf_host_par &K, int phase)
{
    const int Kz = p->knoz;

    // the predictor: (1 - theta) Q^n
    if(phase==1)
    {
        nhf_host_par Q = K;
        Q.n = int(N);
        run(NHK_tq1,Q);
    }

    // the depths of the step (all columns), wl1 of the predictor (own columns), omega
    {
        nhf_host_par Q = K;
        cells(Q,p->imin,p->imin+p->imax,p->jmin,p->jmin+p->jmax,0,1);
        run(NHK_tw,Q);
    }

    if(phase==1)
    {
        nhf_host_par Q = K;
        columns(Q);
        run(NHK_tw1,Q);
    }

    {
        nhf_host_par Q = K;
        columns(Q);
        run(NHK_tom,Q);
    }

    // the boundary values of the open faces
    if(tbc>0)
    {
        nhf_host_par Q = K;
        Q.n = int(tbc)*Kz;
        run(NHK_tbv,Q);
    }

    // the substeps: the ratio per part of a row
    {
        nhf_host_par Q = K;
        run(NHK_tred,Q);
    }
}

// the largest ratio of tr_prep (a wait)
double nhflow_device::tr_ratio(lexer *p)
{
    std::string err;
    be->sync(err);
    ++nsync;

    double rmax = 0.0;
    {
        const long nr = long(p->knox)*NHF_RED;
        std::vector<double> r(nr);
        if(bits==64) get<double>(NA_TRRED,r.data(),nr); else get<float>(NA_TRRED,r.data(),nr);
        for(long q=0; q<nr; ++q)
        rmax = std::max(rmax,r[q]);
    }

    return rmax;
}

// substep s of ns, nhflow_tracer_SI::flushed: the values at its start, the flushed layers
void nhflow_device::tr_flush(lexer *p, const nhf_host_par &K, int s, int ns)
{
        nhf_host_par Q = K;
        Q.r[15] = p->dt/double(ns);
        Q.r[16] = double(s)/double(ns);
        Q.r[17] = double(s+1)/double(ns);

        {
        nhf_host_par R = Q;
        R.n = int(N);
        run(NHK_tco,R);
        }

        {
        nhf_host_par R = Q;
        columns(R);
        run(NHK_tfl,R);
        }
}

// substep s of ns, nhflow_tracer_SI::substep: the ranges of the columns, the face values, the update
void nhflow_device::tr_sub(lexer *p, const nhf_host_par &K, int s, int ns)
{
        const int Kz = p->knoz;
        nhf_host_par Q = K;
        Q.r[15] = p->dt/double(ns);
        Q.r[16] = double(s)/double(ns);
        Q.r[17] = double(s+1)/double(ns);

        {
        nhf_host_par R = Q;
        cells(R,p->imin,p->imin+p->imax,p->jmin,p->jmin+p->jmax,0,1);
        run(NHK_trg,R);
        }

        {
        nhf_host_par R = Q;
        cells(R,-1,p->knox,0,p->knoy,0,Kz);
        R.form = 1;
        run(NHK_tfvk,R);
        }

        {
        nhf_host_par R = Q;
        cells(R,0,p->knox,-1,p->knoy,0,Kz);
        R.form = 2;
        run(NHK_tfvk,R);
        }

        {
        nhf_host_par R = Q;
        columns(R);
        run(NHK_tsub,R);
        }
}

// after the substeps: the ghost values (nhflow_tracer_SI::ghosts); phase 0 the sums of the log and the gauges
void nhflow_device::tr_fin(lexer *p, const nhf_host_par &K, int phase)
{
    // the ghost values (output, the density of the outer columns)
    {
        nhf_host_par Q = K;
        cells(Q,p->imin,p->imin+p->imax,p->jmin,p->jmin+p->jmax,0,1);
        run(NHK_tgh,Q);
    }

    // the sums of the log, the gauges (the step)
    if(phase==0)
    {
        nhf_host_par Q = K;
        run(NHK_tst,Q);

        if(!tgcell.empty())
        {
        nhf_host_par R = K;
        R.n = int(tgcell.size());
        run(NHK_tgv,R);
        }
    }
}

// A 620 in the last pass, before the faces: si_old_closed, the predictor of the tracers, the density and its pressure gradient
// (density, baroclinic), the tracers back
void nhflow_device::tr_density(lexer *p, const nhf_host_par &H)
{
    tr_dens_a(p,H);
    tr_step(p,H,1);
    tr_dens_b(p,H);
}

// tr_density before the predictor of the tracers: si_old_closed, the tracers saved
void nhflow_device::tr_dens_a(lexer *p, const nhf_host_par &H)
{
    nhf_host_par K = tr_par(p,H,1);

    // si_old_closed
    for(int dir=1; dir<=3; ++dir)
    {
        if(dir==3 && sbw==0)
        continue;

        nhf_host_par Q = K;
        int *a = Q.a;
        const bool x = dir!=2;
        a[0]=offF[x ? NA_SHX : NA_SHY]; a[1]=offF[x ? NA_SQXN : NA_SQYN]; a[2]=offF[x ? NA_SQXNS : NA_SQYNS];
        a[3]=offB[x ? NB_FS1 : NB_FS2]; a[4]=offI[NI_SBW]; a[6]=offF[NA_SHX]; a[7]=offF[NA_SHY]; a[8]=offF[NA_SQXN];
        a[9]=offF[NA_SQYN]; a[10]=offF[NA_SQXNS]; a[11]=offF[NA_SQYNS];
        Q.form = dir;

        if(dir==3)
        cells(Q,0,int(sbw),0,1,0,1);
        else
        columns(Q);

        run(NHK_tsold,Q);
    }

    auto copy = [&](int dst, int src)
    {
        nhf_host_par Q = H;
        Q.n = int(N);
        Q.form = 0;
        Q.a[0] = 1;
        Q.a[1] = int(offF[dst]);
        Q.a[2] = int(offF[src]);
        run(NHK_scopy,Q);
    };

    copy(NA_TRSV0,NA_TRC0);
    if(tnt>1)
    copy(NA_TRSV1,NA_TRC1);
}

// tr_density after the predictor of the tracers: the density, its pressure gradient, the tracers back
void nhflow_device::tr_dens_b(lexer *p, const nhf_host_par &H)
{
    nhf_host_par K = tr_par(p,H,1);

    auto copy = [&](int dst, int src)
    {
        nhf_host_par Q = H;
        Q.n = int(N);
        Q.form = 0;
        Q.a[0] = 1;
        Q.a[1] = int(offF[dst]);
        Q.a[2] = int(offF[src]);
        run(NHK_scopy,Q);
    };

    {
        nhf_host_par Q = K;
        cells(Q,p->imin,p->imin+p->imax,p->jmin,p->jmin+p->jmax,0,1);
        run(NHK_trho,Q);
    }

    {
        nhf_host_par Q = K;
        cells(Q,-1,p->knox,0,p->knoy,0,1);
        Q.form = 1;
        run(NHK_tbcf,Q);
    }

    {
        nhf_host_par Q = K;
        cells(Q,0,p->knox,-1,p->knoy,0,1);
        Q.form = 2;
        run(NHK_tbcf,Q);
    }

    {
        nhf_host_par Q = K;
        columns(Q);
        run(NHK_tbcc,Q);
    }

    copy(NA_TRC0,NA_TRSV0);
    if(tnt>1)
    copy(NA_TRC1,NA_TRSV1);
}

// the log and the gauges of the step (after the step: a wait)
void nhflow_device::tr_log(lexer *p)
{
    if(tnt==0 || chk_rows)
    return;

    std::string err;
    be->sync(err);

    nhflow_tracer_SI *t = si->ptrc;
    nhflow_tracer_SI::stats st;
    nhflow_tracer_SI::stats_zero(st);

    {
        const long nr = long(p->knox)*NHF_RED;
        std::vector<double> r(12*nr);
        if(bits==64) get<double>(NA_TRST,r.data(),12*nr); else get<float>(NA_TRST,r.data(),12*nr);

        for(long q=0; q<nr; ++q)
        {
        const double *v = r.data() + 12*q;
        st.mass[0] += v[0]; st.mass[1] += v[1];
        st.bin[0] += v[2]; st.bin[1] += v[3];
        st.clip[0] += v[4]; st.clip[1] += v[5];
        st.nviol += v[6];
        st.cmin[0] = std::min(st.cmin[0],v[7]); st.cmin[1] = std::min(st.cmin[1],v[8]);
        st.cmax[0] = std::max(st.cmax[0],v[9]); st.cmax[1] = std::max(st.cmax[1],v[10]);
        }
    }

    nhflow_tracer_SI::reduce(p,st);
    t->write_log(p,st,tnsub,trmax);

    if(!tgcell.empty())
    {
        std::vector<double> val(3*tnt*tgcell.size()), dist = tgdist;
        if(bits==64) get<double>(NA_TRGV,val.data(),long(val.size())); else get<float>(NA_TRGV,val.data(),long(val.size()));
        nhflow_tracer_SI::gauge_combine(p,dist,val);
        nhflow_tracer_SI::gauge_write(p,val);
    }
}
