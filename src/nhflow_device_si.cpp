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
#include"si_eta2D.h"
#include"reefmg_device.h"
#include"matrix2D.h"
#include"vec2D.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_curv.h"
#include"sflow_curv.h"
#include"patchBC_codes.h"
#include"open_edge.h"
#include"met_forcing.h"
#include<chrono>
#include<cmath>
#include<cstdlib>
#include<sstream>

//  NHFLOW on a device (N 60): the hydrostatic semi-implicit step (A 510 12/13, A 520 0) of nhflow_momentum_SI in the
//  form of the refined grids (tp2: step_single without the second-order time levels; on one curvilinear grid with
//  REEF3D_NHFLOW_SI_BLOCKFORM=1) and with the second-order time levels on one grid, Cartesian or curvilinear, and on
//  the blocks and refined patches (tl2: stl), the fourth-order operators on uniform grids, with the kernels of
//  nhflow_device_kernels_si.h.  The eta system (ax, ay, rhsW, bdiag; the wetting and drying iteration) is solved by the
//  host with si_eta2D::solve_wetdry of the CPU object: the device waits once per pass for it.

namespace
{
    // the difference of the check mode: a value of the device that is not finite where the CPU's is counts as infinite
    double nhf_cdiff(double v, double c)
    {
        if(!std::isfinite(v))
        return std::isfinite(c) ? INFINITY : 0.0;
        return fabs(v-c);
    }

    double si_now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }
}

std::string nhflow_device::si_unsupported(lexer *p, fdm_nhf *d, bool mb)
{
    std::vector<std::string> w;
    auto no = [&](bool c, const char *what){ if(c) w.push_back(what); };

    no(p->geo_mb>0 && !mb,"the semi-implicit step on blocks (G 50 1 with blocks: a later stage)");
    no(p->A510==1,"the one-step predictor (A 510 11; the device has A 510 12, 13)");
    if(p->A520>0)
    {
    no(p->A541>0.0,"dry walls (A 541) with the non-hydrostatic pressure in the semi-implicit step");
    no(p->A507!=0,"A 507");
    no(p->A630>0,"regions of the non-hydrostatic pressure (A 630)");
    }
    no(p->A549!=0,"the semi-Lagrangian advection (A 549)");
    // the momentum diffusion: A 512 2 on one grid implicit along the layers (si_hdiff), on the blocks explicit (hdiffusion);
    // the turbulence models of the explicit step (nhflow_device::turbulence), on one grid
    no(p->A560>0 && mb,"a turbulence model (A 560) on blocks or patches");
    no(p->A560>0 && p->A627_c>0.0,"the floor of the eddy viscosity of a turbulence model (A 627)");
    no(p->A519!=0 && p->A519!=1,"the wall friction A 519 2");
    no(p->A620>0 && p->A600==0,"the density (A 620) without tracers (A 600)");
    no(p->A623>0 && p->A600==0,"the stratified mixing (A 623) without tracers (A 600)");
    no(p->A550>0,"wave breaking (A 550)");
    no(d->met!=nullptr && (d->met->wind || d->met->pressure),"wind and air pressure (W 200) in the semi-implicit step");
    no(p->j_dir!=1,"the semi-implicit step with one cell in y");
    no(p->knoz>NHF_SKZ,"more than 32 sigma layers in the semi-implicit step");
    no(p->F50<1 || p->F50>4,"F 50 other than 1-4 (the ghost cells of the level)");
    no(p->B529>0,"the edge mass balance (B 529) in the semi-implicit step");

    std::string s;
    for(size_t n=0; n<w.size(); ++n)
    s += (n>0 ? ", " : "") + w[n];
    return s;
}

// ---------------------------------------------------------------------------------------------------------------------

nhf_host_par nhflow_device::si_par(lexer *p)
{
    nhf_host_par H = *H0;
    H.dt = p->dt;
    H.g = fabs(p->W22);
    H.th = p->A535;
    H.a538 = p->A538;
    H.a545 = p->A545*p->A544;
    H.a546 = si!=nullptr ? si->thin_depth(p) : p->A546;
    H.a548 = p->A548;
    H.si = (sqini ? 1 : 0) | (svisc ? 2 : 0) | (((stl && !sblk) ? scvn : p->A539>=1) ? 4 : 0) | ((p->A519==1 || p->A519==2) ? 8 : 0)
         | (stl ? 16 : 0) | (tlh ? 1024 : 0) | ((stl && houx) ? 32 : 0) | ((stl && houy) ? 64 : 0) | (szon==2 ? 256 : 0);
    return H;
}

// the geometry of the columns (NA_SGE) from the CPU's functions (nhflow_momentum_SI::fdn, flen, carea, fnorm, fcorr,
// hdiffusion, nhflow_timestep_SI)
void nhflow_device::si_geometry(lexer *p)
{
    std::vector<double> ge(NHF_SG*NS,0.0);
    const int mg = p->marge;
    const int jm = p->jmax;
    int i,j;

    for(i=-1; i<=p->knox; ++i)
    for(j=-1; j<=p->knoy; ++j)
    {
        const long q = long(i-p->imin)*jm + (j-p->jmin);
        double *g = ge.data() + NHF_SG*q;

        if(p->geo_curv==1)
        {
        double nx,ny,len;
        const double d1 = sflow_curv::dnorm(p,1,i,j), d2 = sflow_curv::dnorm(p,2,i,j);
        g[0] = d1>1.0e-12 ? d1 : 1.0e-12;
        g[1] = d2>1.0e-12 ? d2 : 1.0e-12;
        g[2] = p->LEN1[q];
        g[3] = p->LEN2[q];
        g[4] = p->AREA2D[q];
        nhflow_curv::normal(p,1,i,j,nx,ny,len);
        g[5] = nx; g[6] = ny;
        nhflow_curv::normal(p,2,i,j,nx,ny,len);
        g[7] = nx; g[8] = ny;
        double kx,ky;
        sflow_curv::kvec(p,1,i,j,kx,ky);
        g[9] = kx; g[10] = ky;
        sflow_curv::kvec(p,2,i,j,kx,ky);
        g[11] = kx; g[12] = ky;
        g[13] = p->XC2D[q+jm] - p->XC2D[q];
        g[14] = p->YC2D[q+jm] - p->YC2D[q];
        g[15] = p->XC2D[q+1] - p->XC2D[q];
        g[16] = p->YC2D[q+1] - p->YC2D[q];

            if(i>=0 && i<p->knox && j>=0 && j<p->knoy)
            {
            double cE,cW,cN,cS;
            nhflow_curv::lapcoef(p,i,j,cE,cW,cN,cS);
            g[17] = cE; g[18] = cW; g[19] = cN; g[20] = cS;
            g[21] = 1.0/nhflow_curv::width1(p,i,j);
            g[22] = 1.0/nhflow_curv::width2(p,i,j);
            g[23] = sflow_curv::inv2(p,i,j);
            }
        }

        else
        {
        g[0] = p->DXP[i+mg];
        g[1] = p->DYP[j+mg];
        g[2] = p->j_dir==1 ? p->DYN[j+mg] : 1.0;
        g[3] = p->DXN[i+mg];
        g[4] = p->DXN[i+mg]*(p->j_dir==1 ? p->DYN[j+mg] : 1.0);
        g[5] = 1.0; g[6] = 0.0;
        g[7] = 0.0; g[8] = 1.0;
        }
    }

    if(bits==64) put<double>(NA_SGE,ge.data(),NHF_SG*NS); else put<float>(NA_SGE,ge.data(),NHF_SG*NS);
}

bool nhflow_device::si_attach(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_momentum_SI *m, std::string &err)
{
    if(m==nullptr)
    {
    err = "the semi-implicit momentum object";
    return false;
    }

    // relaxation zones (also those of B 520 1, 2; the blocks: B 522): with the second-order time levels (relax() of the
    // CPU has nothing to do with the open edges alone)
    if(nz>0 && szon==0)
    {
    err = "relaxation zones in the semi-implicit step";
    return false;
    }

    si = m;
    spgc = pgc;
    sd = d;
    srk = p->A510==3 ? 3 : 2;
    svisc = m->visc;
    sqini = false;

    // the boundary faces of the edges (bc_setup): the type of every face as the CPU sets it; the device has the walls and
    // the open edges B 520 3-6 (Riemann, Flather, clamped level, clamped discharge)
    {
    const int inflow_open  = (p->B98>=3 || p->B60>=1) ? 1 : 0;
    const int outflow_open = (p->B99>=3 || p->B60>=1) ? 1 : 0;
    std::vector<int> fl;
    std::vector<double> fg;
    int nother = 0;

    for(int n=0; n<p->gcbsl4_count; ++n)
    {
        if(p->gcbsl4[n][3]<=0)
        continue;

        const int i = p->gcbsl4[n][0], j = p->gcbsl4[n][1], cs = p->gcbsl4[n][3], bc = p->gcbsl4[n][4];

        if(p->j_dir==0 && (cs==2 || cs==3))
        continue;

        int fi=i, fj=j, gi=i, gj=j;
        double sg = 1.0;
        if(cs==1) {fi=i-1; gi=i-1; sg= 1.0;}
        if(cs==4) {gi=i+1; sg=-1.0;}
        if(cs==3) {fj=j-1; gj=j-1; sg= 1.0;}
        if(cs==2) {gj=j+1; sg=-1.0;}

        const bool xf = (cs==1 || cs==4);
        const int dir = xf ? 1 : 2;

        // 0 wall, 1 discharge, 2 level, 3 Riemann, 4 Flather (bc_type of the CPU)
        int type = 0;

        if(open_edge(p,cs,bc,i,j) && m->method[cs]>0)
        {
        const int me = m->method[cs];
        type = me==3 ? 3 : (me==4 ? 4 : (me==5 ? 2 : (me==6 ? 1 : 0)));
        }

        else
        if((bc==1 || bc==6) && inflow_open==1)
        {
        if(hbc_faces)
        type = 1;
        else
        ++nother;
        }

        else
        if((bc==2 || bc==7 || bc==8) && outflow_open==1)
        {
        if(hbc_faces)
        type = ((p->F50==2 || p->F50==4) && p->B99<3) ? 2 : 3;
        else
        ++nother;
        }

        else
        if(patch_bc(bc))
        ++nother;

        const int v[10] = {fi,fj,dir,i,j,gi,gj,cs,type,int(sg)};
        fl.insert(fl.end(),v,v+10);

        // the geometry of the face (bc_setup): the normal distance of the centres, the width of the cell across it, its length,
        // the unit normal
        double nx,ny,dxp,ds,dxn;
        const long qf = long(fi-p->imin)*p->jmax + (fj-p->jmin);
        const long qc = long(i-p->imin)*p->jmax + (j-p->jmin);
        const int mg = p->marge;

        if(p->geo_curv==1)
        {
        double len;
        const double dn = sflow_curv::dnorm(p,dir,fi,fj);
        dxp = dn>1.0e-12 ? dn : 1.0e-12;
        ds = xf ? p->LEN1[qf] : p->LEN2[qf];
        dxn = p->AREA2D[qc]/std::max(ds,1.0e-20);
        nhflow_curv::normal(p,dir,fi,fj,nx,ny,len);
        }

        else
        {
        dxp = xf ? p->DXP[fi+mg] : p->DYP[fj+mg];
        dxn = xf ? p->DXN[i+mg] : p->DYN[j+mg];
        ds = xf ? (p->j_dir==1 ? p->DYN[fj+mg] : 1.0) : p->DXN[fi+mg];
        nx = xf ? 1.0 : 0.0;
        ny = xf ? 0.0 : 1.0;
        }

        const double gv[5] = {dxp,dxn,ds,nx,ny};
        fg.insert(fg.end(),gv,gv+5);
    }

    if(nother>0)
    {
    err = "open boundaries other than the edges B 520 3-6 in the semi-implicit step";
    return false;
    }

    if(long(fl.size())!=10*sbw)
    {
    err = "the boundary faces of the semi-implicit step";
    return false;
    }

    for(long q=0; q<10*sbw; ++q)
    I[offI[NI_SBW]+q] = fl[q];

    if(bits==64) put<double>(NA_SBF,fg.data(),5*sbw); else put<float>(NA_SBF,fg.data(),5*sbw);

    // the cells with radiating faces: their faces in the order of the list (bdiag)
    std::vector<std::vector<int>> cf;
    std::vector<long> cq;

    for(long e=0; e<sbw; ++e)
    if(fl[10*e+8]==3 || fl[10*e+8]==4)
    {
        const long q = long(fl[10*e+3]-p->imin)*p->jmax + (fl[10*e+4]-p->jmin);
        long w = -1;
        for(size_t r=0; r<cq.size(); ++r)
        if(cq[r]==q)
        w = long(r);

        if(w<0)
        {
        cq.push_back(q);
        cf.push_back(std::vector<int>());
        w = long(cq.size())-1;
        }

        cf[w].push_back(int(e));
    }

    sbc = long(cq.size());

    for(long r=0; r<sbc; ++r)
    {
    int *c = I + offI[NI_SBC] + 6*r;
    c[0] = int(cq[r]);
    c[1] = int(cf[r].size());
    for(size_t m=0; m<4; ++m)
    c[2+m] = m<cf[r].size() ? cf[r][m] : 0;
    }
    }

    si_geometry(p);

    // the second-order time levels: the fourth-order operators with uniform spacing (ho_begin), the walls of the cells
    if(stl)
    {
        if(!m->tl2)
        {
        err = "the time levels of the semi-implicit step";
        return false;
        }

    double ux=0.0, uy=0.0;

    for(int q=0; q<p->knox; ++q)
    ux = std::max(ux,fabs(p->DXN[q+p->marge] - p->DXN[p->marge])/p->DXN[p->marge]);

    for(int q=0; q<p->knoy; ++q)
    uy = std::max(uy,fabs(p->DYN[q+p->marge] - p->DYN[p->marge])/p->DYN[p->marge]);

    houx = ux<1.0e-8;
    houy = uy<1.0e-8 && p->j_dir==1;

        // one curvilinear grid: fourth order on a turned uniform grid of rectangles only (ho_turned)
        if(p->geo_curv==1)
        {
        if(m->hoT<0 && !sblk)
        m->ho_turned(p,pgc);

        houx = houy = m->hoT==1;
        scvn = m->cvE;
        }

        // the grids of nhflow_amr: nhflow_device_mb::ho_setup
        if(sblk)
        houx = houy = scvn = false;

    }

    // (the coupled system of the refined grids, tp2: the walls of the slopes as well)
    if(stl || cnh)
    si_tlwalls(p);

    nh_attach(p);

    // the roughness of the bed, the viscosities of the cells (static: VISC; EV 0 without A 547)
    {
    std::vector<double> v(N,0.0);

    for(long q=0; q<N; ++q)
    v[q] = d->VISC[q];

    if(bits==64) put<double>(NA_VISC,v.data(),N); else put<float>(NA_VISC,v.data(),N);

    if(bits==64) put<double>(NA_KS,d->ks.V,NS); else put<float>(NA_KS,d->ks.V,NS);
    }

    // the tracers and the density (A 600, A 620)
    tr_attach(p,d);

    return true;
}

// the check mode: the state of the CPU object of the step before (its face discharges and transport) to the device
void nhflow_device::si_push(lexer *p)
{
    if(si==nullptr)
    return;

    std::string err;
    be->sync(err);

    // (the private arrays of the CPU object in their layout: lget to the full layout of IJK)
    std::vector<std::function<void()>> jobs;
    auto put3 = [&](int a, const double *v)
    {
        jobs.push_back([this,p,a,v]()
        {
        static thread_local std::vector<double> full;
        full.assign(std::max<size_t>(size_t(si->fN),size_t(N)),0.0);
        si->lget(p,v,full.data());
        if(bits==64) put<double>(a,full.data(),N); else put<float>(a,full.data(),N);
        });
    };
    auto put2 = [&](int a, const double *v){ if(bits==64) put<double>(a,v,NS); else put<float>(a,v,NS); };

    sqini = si->qini;

    if(sqini)
    {
    put3(NA_SQX,si->Qx);
    put3(NA_SQY,si->Qy);
    put3(NA_STX,si->Tx);
    put3(NA_STY,si->Ty);
    put2(NA_SQXS,si->qx.V);
    put2(NA_SQYS,si->qy.V);
    }

    if(stl)
    {
    put3(NA_TLAU,si->accU);
    put3(NA_TLAV,si->accV);
    put3(NA_TLAW,si->accW);
    }

    if(tlh)
    {
    put2(NA_TLHX,si->nHxo.data());
    put2(NA_TLHY,si->nHyo.data());
    tlini = !std::isnan(si->nOmP[0]);
    if(tlini)
    { if(bits==64) put<double>(NA_TLOM,si->nOmP.data(),NF); else put<float>(NA_TLOM,si->nOmP.data(),NF); }
    }

    // the coupled system (A 520 > 0): phi of the step before and before that, its discharges, the levels
    if(cnh)
    {
    put3(NA_CPH,si->PHI);
    put3(NA_CPO,si->PHIo);
    put3(NA_CNX,si->NQx);
    put3(NA_CNY,si->NQy);
    put2(NA_CWO,si->nWLo.data());
    chist = si->nEtaP.size()==size_t(NS);
    cfresh = false;                  // (the hierarchy is built new, as after a checkpoint: si_pull)
    if(chist)
    put2(NA_CEP,si->nEtaP.data());
    }

    nhf_jobs(jobs,N);

    tr_push(p,sd);
}

// the state of the semi-implicit step of the device to the CPU object, for a checkpoint: the arrays of si_push
void nhflow_device::si_pull(lexer *p)
{
    if(si==nullptr || !sqini)
    return;

    std::string err;
    be->sync(err);

    std::vector<std::function<void()>> jobs;
    auto get3 = [&](int a, double *v)
    {
        jobs.push_back([this,p,a,v]()
        {
        static thread_local std::vector<double> full;
        full.assign(std::max<size_t>(size_t(si->fN),size_t(N)),0.0);
        if(bits==64) get<double>(a,full.data(),N); else get<float>(a,full.data(),N);
        si->lset(p,v,full.data());
        });
    };
    auto get2 = [&](int a, double *v){ if(bits==64) get<double>(a,v,NS); else get<float>(a,v,NS); };
    auto getf = [&](int a, double *v){ if(bits==64) get<double>(a,v,N); else get<float>(a,v,N); };

    // (the CPU object has the state of a step now: the new patches of a regrid take it, nhflow_amr::si_regrids)
    si->qini = true;

    get3(NA_SQX,si->Qx);
    get3(NA_SQY,si->Qy);
    get3(NA_STX,si->Tx);
    get3(NA_STY,si->Ty);
    get2(NA_SQXS,si->qx.V);
    get2(NA_SQYS,si->qy.V);

    // the second-order time levels of one grid
    if(stl)
    {
    get3(NA_TLAU,si->accU);
    get3(NA_TLAV,si->accV);
    get3(NA_TLAW,si->accW);
    }

    if(tlh)
    {
    get2(NA_TLHX,si->nHxo.data());
    get2(NA_TLHY,si->nHyo.data());
    if(tlini)
    { if(bits==64) get<double>(NA_TLOM,si->nOmP.data(),NF); else get<float>(NA_TLOM,si->nOmP.data(),NF); }
    }

    if(cnh)
    {
    get3(NA_CPH,si->PHI);
    get3(NA_CPO,si->PHIo);
    get3(NA_CNX,si->NQx);
    get3(NA_CNY,si->NQy);
    get2(NA_CWO,si->nWLo.data());
    cfresh = false;
        if(chist)
        {
        si->nEtaP.resize(NS);
        get2(NA_CEP,si->nEtaP.data());
        // (phi of the guess and of the fourth-order part are one array of the device)
        si->nPhiP.resize(si->nh_NC);
        getf(NA_CPO,si->nPhiP.data());
        }
    }

    nhf_jobs(jobs,N);

    // the wet pattern from which the next eta solve starts
    if(sgsolves>0 && sgstate==1 && bits==32)
    {
    const float *e = (const float*)F + offF[NA_SGW];
    const int *E = I + offI[NI_SGE];
    for(long m=0; m<sgn; ++m)
    si->psi->wd_state()[E[4*m+1]] = p->A537==1 ? e[m] : 1.0;
    }

    // the pressure gradient of the density (A 620): the estimate of the next step takes that of this one
    if(tnt>0 && p->A620>0)
    {
    getf(NA_TRBFX,si->BFx);
    getf(NA_TRBFY,si->BFy);
    getf(NA_TRBX,si->Bx);
    getf(NA_TRBY,si->By);
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// the step (nhflow_momentum_SI::step_single with tp2)
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::si_copy(lexer *p, long n, std::initializer_list<int> pairs)
{
    nhf_host_par K = si_par(p);
    K.n = int(n);
    K.form = 0;
    int m = 0;
    const int *v = pairs.begin();
    for(size_t c=0; c<pairs.size(); c+=2, ++m)
    {
    K.a[1+2*m] = int(offF[v[c]]);
    K.a[2+2*m] = v[c+1]>=0 ? int(offF[v[c+1]]) : -1;
    }
    K.a[0] = m;
    run(NHK_scopy,K);
}

// one step of one grid: the parts in the order of nhflow_momentum_SI::step_single (tp2); the multi-block grid runs the same
// parts with the fills between the grids (nhflow_device_mb.cpp)
void nhflow_device::si_step(lexer *p)
{
    // the turbulence model at the start of the step (driver_loop_nhflow: nhflow_turbulence::start before the momentum, with
    // the sigma grid of the level of the state: nhflow_momentum_SI::step_single updates it at its end with A 560)
    phase(0);
    if(tm>0)
    turbulence(p);

    phase(1);
    si_begin(p);

    for(int pass=0; pass<2; ++pass)
    {
        // si_corrector: the face discharges back to t^n
        if(pass>0)
        {
        phase(9);
        si_corrector(p);
        }

        si_pass(p,pass);
    }

    phase(10);
    si_end(p);
    phase(11);
    si_reduce(p);
    phase(-1);
}

// REEF3D_NHFLOW_DEVICE_PHASES: the end of the part before, the start of part id (-1: none)
void nhflow_device::phase(int id)
{
    if(phmode<=0)
    return;

    if(phmode>=2)
    {
    std::string err;
    be->sync(err);
    }

    const double t = si_now();
    const double b = be->busy();

    if(phcur>=0)
    {
    pht[phcur] += t - phlast;
    phb[phcur] += b - phbusy;
    phs[phcur] += nsync - phsync;
    }

    phcur = id;
    phlast = t;
    phbusy = b;
    phsync = nsync;
}

// si_begin: the boundary state of the step, t^n, the eddy viscosity, the face depths, the friction, the open faces, Q^n
void nhflow_device::si_begin(lexer *p)
{
    nhf_host_par H = si_par(p);


    // the background of the open edges of this step (B 510-514, B 523); their ghost cells of the state and of the stage
    // arrays UHa, UHb (inflow_nhflow, rkinflow_nhflow)
    background(p);

    if(ne>0)
    edges(p);

    if(hbc && !hbc_done)
    hbc(0);

    // si_begin: the state of t^n (the momenta read in place: the state changes only in eta_update and cell_update, after
    // the passes)
    si_copy(p,NS,{NA_SE0,NA_E0, NA_SWL0,NA_WL});

    // A 547: the algebraic eddy viscosity of t^n
    if(p->A560==0 && (p->A547_c>0.0 || p->A547_nu0>0.0))
    {
        // A 623: N^2 of the tracers of t^n, the stability functions
        const bool kv = tr_kv(p);

        if(kv)
        tr_n2(p,H);

        nhf_host_par K = kv ? tr_par(p,H,0) : H;
        cells(K,p->imin,p->imin+p->imax,p->jmin,p->jmin+p->jmax,0,1);
        K.a547c = p->A547_c*0.4;
        K.a547n = p->A547_nu0;
        int *a = K.a;
        a[0]=offF[NA_WL]; a[1]=offF[NA_U]; a[2]=offF[NA_V]; a[3]=offF[NA_KS]; a[4]=offF[NA_DZN]; a[5]=offF[NA_EV];
        a[6]=offB[NB_WET]; a[7]=kv ? int(offF[NA_TRN2]) : -1; a[8]=offF[NA_TRKV]; a[9]=offF[NA_ZP];
        run(NHK_sev,K);
    }

    // face depths
    auto fdep = [&]()
    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_SHX]; a[1]=offF[NA_SHY]; a[2]=offF[NA_WL]; a[3]=offF[NA_E0]; a[4]=offF[NA_DEP]; a[5]=offF[NA_SQXS];
        a[6]=offF[NA_SQYS]; a[7]=offB[NB_FS4]; a[8]=offB[NB_WET]; a[9]=offB[NB_FS1]; a[10]=offB[NB_FS2];
        a[11]=offF[NA_SGE];
        run(NHK_sfdep,K);
    };

    fdep();

    // the first step: the layer face discharges from the cells
    if(!sqini)
    {
        si_copy(p,N,{NA_SQX,-1, NA_SQY,-1});

        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_SHX]; a[1]=offF[NA_SHY]; a[2]=offF[NA_UH0]; a[3]=offF[NA_VH0]; a[4]=offF[NA_SQX]; a[5]=offF[NA_SQY];
        a[6]=offF[NA_SQXS]; a[7]=offF[NA_SQYS]; a[8]=offF[NA_DZN]; a[9]=offF[NA_SGE]; a[10]=offB[NB_FS1]; a[11]=offB[NB_FS2];
        run(NHK_sqini,K);

        fdep();
    }

    // friction, bdiag = 0
    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_SGMX]; a[1]=offF[NA_SGMY]; a[2]=offF[NA_SGMC]; a[3]=offF[NA_SHX]; a[4]=offF[NA_SHY]; a[5]=offF[NA_SQX];
        a[6]=offF[NA_SQY]; a[7]=offF[NA_U]; a[8]=offF[NA_V]; a[9]=offF[NA_KS]; a[10]=offF[NA_WL]; a[11]=offF[NA_DZN];
        a[12]=offF[NA_SGE]; a[13]=offF[NA_SBD]; a[14]=offB[NB_FS1]; a[15]=offB[NB_FS2]; a[16]=offB[NB_FS4]; a[17]=offB[NB_WET];
        run(NHK_sfric,K);
    }

    // the boundary faces of the edges (bc_setup): the ghost level of the open edges on copies of WL and eta
    // (fsfinflow_nhflow), the faces
    if(sbw>0)
    {
        if(!hbc_done)
        si_copy(p,NS,{NA_SWLB,NA_WL, NA_SETB,NA_E0});

        if(ne>0)
        edgewl(NA_SETB,NA_SWLB);

        if(hbc && !hbc_done)
        hbc(1);

        hbc_done = false;

        nhf_host_par K = H;
        K.n = int(sbw);
        int *a = K.a;
        a[0]=offI[NI_SBW]; a[1]=offF[NA_SHX]; a[2]=offF[NA_SHY]; a[3]=offF[NA_SALX]; a[4]=offF[NA_SALY]; a[5]=offF[NA_SGMX];
        a[6]=offF[NA_SGMY]; a[7]=offF[NA_SAX]; a[8]=offF[NA_SAY]; a[9]=offF[NA_SKX]; a[10]=offF[NA_SKY]; a[11]=offF[NA_SQXE];
        a[12]=offF[NA_SQYE]; a[13]=offF[NA_SGX0]; a[14]=offF[NA_SGY0]; a[15]=offF[NA_SQXS]; a[16]=offF[NA_SQYS];
        a[17]=offF[NA_SQX]; a[18]=offF[NA_SQY]; a[19]=offF[NA_SBF]; a[20]=offF[NA_SBN]; a[21]=offF[NA_SBQ];
        a[22]=offF[NA_U]; a[23]=offF[NA_V]; a[24]=offF[NA_W]; a[25]=offF[NA_SWL0]; a[26]=offF[NA_SE0]; a[27]=offF[NA_SWLB];
        a[28]=offF[NA_SETB]; a[29]=offF[NA_DEP]; a[30]=offF[NA_UH0]; a[31]=offF[NA_VH0]; a[32]=offF[NA_SETI]; a[33]=offF[NA_KS];
        a[34]=offF[NA_DZN]; a[35]=offB[NB_WET];
        run(NHK_sbc,K);
    }

    if(!sqini)
    si_copy(p,N,{NA_STX,NA_SQX, NA_STY,NA_SQY});

    sqini = true;
    H.si |= 1;

    // Q^n, q^n
    si_copy(p,N,{NA_SQXN,NA_SQX, NA_SQYN,NA_SQY});
    si_copy(p,NS,{NA_SQXNS,NA_SQXS, NA_SQYNS,NA_SQYS});

    // the face depths of the gravity term
    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_SHX]; a[1]=offF[NA_SHY]; a[2]=offF[NA_WL]; a[3]=offB[NB_FS4]; a[4]=offB[NB_WET]; a[5]=offB[NB_FS1];
        a[6]=offB[NB_FS2]; a[7]=offF[NA_E0]; a[8]=offF[NA_DEP]; a[9]=offF[NA_SGE];
        a[10]=offF[NA_TLMX]; a[11]=offF[NA_TLMY];
        run(NHK_smlf,K);
    }

    // the relaxation zones: the targets of the step, their rates (A 505 1: rz_targets)
    if(szon>0)
    si_zones(p);

    if(tlh)
    si_tlbegin(p);
}

// the relaxation zones of the step: the factors (iowave::relax_stage_factor) and the targets, with B 95 those of t^{n+1}
// (wavegen_stage_nhflow), else those of t^n (wavegen_precalc_nhflow); the levels of the targets are those of t^n
void nhflow_device::si_zones(lexer *p)
{
    // B 95 0 with A 505 1: the reference step of the zones from the grid
    if(szon==2)
    si->rz_auto(p,spgc,sd);

    // the exponent of the factors: dt/B 95 (B 95 -1: 1), where the stage acts on the zones (wavegen_stage_nhflow)
    const double f = (p->B95>0.0 && wv.stage) ? p->dt/std::max(p->B95,1.0e-20) : 1.0;

    // ... and of the beach without it: as strong per time as in the explicit step (nhflow_momentum_SI::beach_weights; the
    // beach of a block without a generation zone of its own has both, ioflow_amr_block::zone_columns)
    const double fb = f*((p->B95!=0.0 && p->B98==2) ? 1.0 : nhflow_momentum_SI::beach_factor(p->dt,nhflow_momentum_SI::beach_step_explicit(p,sd,spgc)));

    if(f!=szf || fb!=szfb)
    {
        std::vector<double> g(nz), b(nz), lg(nz), lb(nz);

        auto fac = [&](double r, double w){ return (r>0.0 && r<1.0) ? pow(r,w) : r; };
        auto rate = [&](double r, double w){ return r>=1.0 ? 0.0 : -log(std::max(fac(r,w),1.0e-300)); };

        for(long z=0; z<nz; ++z)
        {
        g[z] = fac(szg[z],f);
        b[z] = fac(szb[z],fb);
        lg[z] = rate(szg[z],f);
        lb[z] = rate(szb[z],fb);
        }

        // (the queued launches of the step before read the factors)
        std::string err;
        be->sync(err);
        ++nsync;

        const std::pair<int,const std::vector<double>*> v[4] = {{NA_ZRG,&g},{NA_ZRB,&b},{NA_RZG,&lg},{NA_RZB,&lb}};
        for(const auto &q : v)
        { if(bits==64) put<double>(q.first,q.second->data(),nz); else put<float>(q.first,q.second->data(),nz); }

        szf = f;
        szfb = fb;
    }

    wave_targets(p,p->B95!=0.0 && wv.stage ? p->simtime + p->dt : p->simtime);

    if(szon==2)
    si_zone_run(si_par(p),0);
}

void nhflow_device::si_zone_run(const nhf_host_par &H, int form)
{
    nhf_host_par K = H;
    K.wph = H0->wph;
    K.wrp = H0->wrp;
    K.wsw = H0->wsw;
    K.n = int(nz);
    K.form = form;
    int *a = K.a;
    a[0]=offI[NI_ZCI]; a[1]=offI[NI_ZCJ]; a[2]=offB[NB_ZFL]; a[3]=offF[NA_ZRG]; a[4]=offF[NA_ZRB]; a[5]=offF[NA_ZET];
    a[6]=offF[NA_TU]; a[7]=offF[NA_TV]; a[8]=offF[NA_TW]; a[9]=offF[NA_DEP]; a[10]=offF[NA_UH0]; a[11]=offF[NA_VH0];
    a[12]=offF[NA_WH0]; a[13]=offB[NB_WET]; a[14]=offB[NB_DEEP]; a[15]=offF[NA_RZS]; a[16]=offF[NA_RZU]; a[17]=offF[NA_RZV];
    a[18]=offF[NA_ZBE]; a[19]=offF[NA_ZBU]; a[20]=offF[NA_RZG]; a[21]=offF[NA_RZB]; a[22]=offF[NA_E0]; a[23]=offF[NA_WL];
    run(NHK_srz,K);
}

// A 505 0: the relaxation zones blended after the solve (nhflow_momentum_SI::relax): the level, the cells, the face discharges
void nhflow_device::si_relax(lexer *p, const nhf_host_par &H)
{
    si_zone_run(H,1);

    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    const bool x = dir==1;
    int *a = K.a;
    a[0]=offF[x ? NA_SHX : NA_SHY]; a[1]=offF[NA_RZS]; a[2]=offF[x ? NA_RZU : NA_RZV]; a[3]=offF[x ? NA_SQX : NA_SQY];
    a[4]=offF[x ? NA_SQXS : NA_SQYS]; a[5]=offF[NA_DZN]; a[6]=offB[x ? NB_FS1 : NB_FS2];
    a[7]=offF[NA_SGE]; a[8]=offF[NA_RZV];
    if(p->geo_curv==1)
    a[2]=offF[NA_RZU];
    run(NHK_srzf,K);
    }

    ghost(NG_ETA,NA_E0);
    ghost(NG_ETA,NA_WL);
}

// the walls of the cells (nhflow_momentum_SI::wall): 1 at a side towards a solid or the outside of the domain; the open
// boundary faces of the step change theirs (nhk_tlw)
void nhflow_device::si_tlwalls(lexer *p)
{
    std::vector<double> v(4*NS,0.0);

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
        const long q = long(i-p->imin)*p->jmax + (j-p->jmin);
        const long nb[4] = {q-p->jmax,q+p->jmax,q-1,q+1};

        for(int s=0; s<4; ++s)
        v[4*q+s] = p->flagslice4[nb[s]]>0 ? 0.0 : 1.0;
    }

    if(bits==64) put<double>(NA_TLWD,v.data(),4*NS); else put<float>(NA_TLWD,v.data(),4*NS);
}

// the second-order time levels of one grid: the time levels of the nonlinear terms (nh_begin), the cells of the
// fourth-order stencils (ho_begin), the open boundary faces of the step (wall_sides)
void nhflow_device::si_tlbegin(lexer *p)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    const double r = p->dt/std::max(p->dt_old,1.0e-20);

    {
        nhf_host_par K = H;
        columns(K);
        K.r[42] = r;
        int *a = K.a;
        a[0]=offF[NA_SHX]; a[1]=offF[NA_SHY]; a[2]=offF[NA_WL]; a[3]=offB[NB_FS4]; a[4]=offB[NB_WET]; a[5]=offB[NB_FS1];
        a[6]=offB[NB_FS2]; a[7]=offF[NA_E0]; a[8]=offF[NA_DEP]; a[9]=offF[NA_SGE]; a[10]=offF[NA_TLMX]; a[11]=offF[NA_TLMY];
        a[12]=offF[NA_SQXS]; a[13]=offF[NA_SQYS]; a[14]=offF[NA_TLHX]; a[15]=offF[NA_TLHY]; a[16]=offB[NB_DEEP];
        run(NHK_tlf,K);
    }

    {
        nhf_host_par K = H;
        K.n = int(NF);
        K.form = tlini ? 0 : 1;
        K.r[43] = 0.5*(1.0+r) + (0.5-p->A535);
        K.a[0]=offF[NA_OMF]; K.a[1]=offF[NA_TLOM];
        run(NHK_tlo,K);
        tlini = true;
    }

    if(stl && (p->geo_curv!=1 || houx))
    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_TLHC]; a[1]=offF[NA_U]; a[2]=offF[NA_V]; a[3]=offF[NA_SWL0]; a[4]=offB[NB_FS4]; a[5]=offB[NB_WET];
        a[6]=offB[NB_DEEP]; a[7]=sblk ? int(offB[NB_HOM]) : -1;
        run(NHK_tlc,K);
    }

    if(sbw>0)
    {
        nhf_host_par K = H;
        K.n = int(sbw);
        K.a[0]=offI[NI_SBW]; K.a[1]=offF[NA_SBN]; K.a[2]=offF[NA_TLWD];
        run(NHK_tlw,K);
    }
}

// si_corrector: the face discharges back to t^n (the second pass)
void nhflow_device::si_corrector(lexer *p)
{
    si_copy(p,N,{NA_SQX,NA_SQXN, NA_SQY,NA_SQYN});
    si_copy(p,NS,{NA_SQXS,NA_SQXNS, NA_SQYS,NA_SQYNS});

    if(!stl)
    return;

    // omega_step: omega from the transport of the estimate; eta of the estimate for the fourth-order part of the gradient
    // (ho_estimate; on a grid that is not orthogonal for its non-orthogonal part)
    if(scvn)
    si_dry_level(p);
    else
    si_copy(p,NS,{NA_TLHE,NA_SETI});

    nhf_host_par H = si_par(p);
    H.si |= 1;

    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_STX]; a[1]=offF[NA_STY]; a[2]=offF[NA_TLDT]; a[3]=offF[NA_DZN]; a[4]=offF[NA_DXN]; a[5]=offF[NA_DYN];
        a[6]=offF[NA_SGE]; a[7]=offB[NB_FS4];
        run(NHK_tld,K);
    }

    si_omega(H,NA_TLDT);

    // mid_depths: the depth of the gravity term with eta^{n+1} of the estimate
    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_SHX]; a[1]=offF[NA_SHY]; a[2]=offF[NA_SWL0]; a[3]=offB[NB_FS4]; a[4]=offB[NB_WET]; a[5]=offB[NB_FS1];
        a[6]=offB[NB_FS2]; a[7]=offF[NA_E0]; a[8]=offF[NA_DEP]; a[9]=offF[NA_SGE]; a[10]=offF[NA_SETI];
        run(NHK_tlm,K);
    }
}

// omega from the layer transport of the step and the change of the water level det (omega_update of the CPU)
void nhflow_device::si_omega(const nhf_host_par &H, int det)
{
    nhf_host_par K = H;
    columns(K);
    int *a = K.a;
    a[0]=offF[NA_OMF]; a[1]=offF[NA_STX]; a[2]=offF[NA_STY]; a[3]=offF[det];
    a[4]=offF[NA_DXN]; a[5]=offF[NA_DYN]; a[6]=offF[NA_DZN];
    a[7]=offB[NB_F4]; a[8]=offB[NB_F7]; a[9]=offB[NB_WET];
    a[10]=offI[NI_TOPK]; a[11]=offI[NI_BEDK];
    run(NHK_omega,K);

    ghost(NG_OMF,NA_OMF);
}

// si_end: the water level, the boundary state, the wetting and drying flags, the cells, the velocities, omega, the tracers
void nhflow_device::si_end(lexer *p)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    // si_end: the faces were done by si_pass; the water level
    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_STX]; a[1]=offF[NA_STY]; a[2]=offF[NA_SWL0]; a[3]=offF[NA_WL]; a[4]=offF[NA_E0]; a[5]=offF[NA_DET];
        a[6]=offF[NA_DEP]; a[7]=offF[NA_DZN]; a[8]=offF[NA_DXN]; a[9]=offF[NA_DYN]; a[10]=offF[NA_SGE]; a[11]=offB[NB_FS4];
        a[12]=offF[NA_SE0];
        a[13]=offF[NA_RZS]; a[14]=offF[NA_SETI]; a[15]=offF[NA_CDE]; a[16]=offF[NA_RZD];
        if(cnh)
        K.si |= 128;
        K.ti[10] = bits==32 ? 1 : 0;
        K.r[54] = 1.0e-6;
        run(NHK_seta,K);
    }

    ghost(NG_ETA,NA_E0);
    ghost(NG_ETA,NA_WL);
    ghost(NG_DET,NA_DET);

    // level_ghosts: the ghost level of the open faces (the boundary state of the step)
    if(sbw>0)
    {
        nhf_host_par K = H;
        K.n = int(sbw);
        int *a = K.a;
        a[0]=offI[NI_SBW]; a[1]=offF[NA_SBN]; a[2]=offF[NA_E0]; a[3]=offF[NA_WL]; a[4]=offF[NA_SETB]; a[5]=offF[NA_SWLB];
        run(NHK_slg,K);
    }

    // the wetting and drying flags (nhflow_fsf_f::wetdry on copies of WL and eta; a dry cell with water above 2 A 544 is
    // wet)
    si_copy(p,NS,{NA_SWLB,NA_WL, NA_SETB,NA_E0});
    wetdry(NA_SETB,NA_UH0,NA_VH0,NA_WH0,NA_SWLB,false);

    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_WL]; a[1]=offB[NB_WET]; a[2]=offB[NB_FS4];
        run(NHK_swet,K);
    }

    ghostb(NB_WET);

    // the cells
    {
        nhf_host_par K = H;
        columns(K);
        int *a = K.a;
        a[0]=offF[NA_SHX]; a[1]=offF[NA_SHY]; a[2]=offF[NA_SETI]; a[3]=offF[NA_DEP]; a[4]=offF[NA_SGX0]; a[5]=offF[NA_SGY0];
        a[6]=offF[NA_SCX0]; a[7]=offF[NA_SCY0]; a[8]=offF[NA_SWL0]; a[9]=offF[NA_SGMC]; a[10]=offF[NA_SUD]; a[11]=offF[NA_SVD];
        a[12]=offF[NA_SUP]; a[13]=offF[NA_UH0]; a[14]=offF[NA_VH0]; a[15]=offF[NA_WH0]; a[16]=offF[NA_OMF]; a[17]=offF[NA_VISC];
        a[18]=offF[NA_EV]; a[19]=offF[NA_DXP]; a[20]=offF[NA_DYP]; a[21]=offF[NA_DZN]; a[22]=offF[NA_DZP]; a[23]=offF[NA_SGE];
        a[24]=offF[NA_SWP]; a[25]=offB[NB_FS4]; a[26]=offB[NB_WET];
        a[27]=p->A620>0 ? int(offF[NA_TRBX]) : -1; a[28]=p->A620>0 ? int(offF[NA_TRBY]) : -1;
        a[29]=offF[NA_WL]; a[33]=offF[NA_TLWD]; a[34]=offF[NA_TLFX]; a[35]=offF[NA_TLFY]; a[36]=offF[NA_TLHC];
        a[37]=offF[NA_SE0]; a[38]=offF[NA_CDE]; a[39]=offF[NA_CWH]; a[40]=offF[NA_CNX]; a[41]=offF[NA_CNY]; a[42]=offF[NA_CPH];
        a[43]=offF[NA_CAC]; a[44]=offF[NA_RZS]; a[45]=offF[NA_RZU]; a[46]=offF[NA_RZV];
        K.r[49] = p->A558;
        if(cnh)
        K.si |= 128;
        run(NHK_scell,K);
    }

    // A 505 0: the relaxation zones after the solve
    if(szon==1)
    si_relax(p,H);

    // finish: the acceleration of the implicit part of the step
    if(stl)
    {
        nhf_host_par K = H;
        cells(K,0,H.knox,0,H.knoy,0,H.knoz);
        int *a = K.a;
        a[0]=offF[NA_UH0]; a[1]=offF[NA_VH0]; a[2]=offF[NA_WH0]; a[3]=offF[NA_SUP]; a[4]=offF[NA_SVP]; a[5]=offF[NA_SWP];
        a[6]=offF[NA_TLAU]; a[7]=offF[NA_TLAV]; a[8]=offF[NA_TLAW]; a[9]=offF[NA_WL]; a[10]=offF[NA_SWL0];
        a[11]=offB[NB_F4]; a[12]=offB[NB_WET];
        run(NHK_tla,K);
    }

    // finish: the velocities (velcalc, one limiter), the ghost cells, omega from the layer transport
    {
        nhf_host_par K = H;
        K.nlim = 1;
        K.ti[11] = p->B60==1 ? 1 : 0;
        K.r[55] = 0.1*p->A531;
        cells(K,0,H.knox,0,H.knoy,0,H.knoz);
        int *a = K.a;
        a[0]=offF[NA_UH0]; a[1]=offF[NA_VH0]; a[2]=offF[NA_WH0]; a[3]=offF[NA_U]; a[4]=offF[NA_V]; a[5]=offF[NA_W];
        a[6]=offF[NA_WL]; a[7]=offB[NB_F4]; a[8]=offB[NB_WET]; a[9]=offB[NB_DEEP];
        run(NHK_vel,K);
    }

    ghost(NG_U,NA_U);
    ghost(NG_V,NA_V);
    pair(NA_U,NA_V);
    ghost(NG_W,NA_W);

    ghost(NG_UH,NA_UH0);
    ghost(NG_VH,NA_VH0);
    pair(NA_UH0,NA_VH0);
    ghost(NG_WH,NA_WH0);

    // (A 505 1: deta/dt without the damping of the zones, a source spread over the layers)
    if(szon==2)
    ghost(NG_DET,NA_RZD);

    si_omega(H,szon==2 ? NA_RZD : NA_DET);

    // the tracers (A 600) with the transport of the step (the multi-block grid: nhflow_device_mb::tr_run, after the fills)
    if(tnt>0 && !tr_mb)
    tr_step(p,H,0);
}

// the parameters of the tracer step (si_end, si_pend)
nhf_host_par nhflow_device::tr_host(lexer *p, int phase)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;
    return H;
}

// the maxima of the step for the time step and the check of the state, the log of the tracers
void nhflow_device::si_reduce(lexer *p)
{
    // the maxima of the state for the time step and the check of the state (nhk_reduce, as the explicit step)
    {
        nhf_host_par K = *H0;
        int *a = K.a;
        a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[NA_WL]; a[4]=offF[NA_OMF]; a[5]=offF[NA_RED];
        a[6]=offB[NB_F4]; a[7]=offB[NB_F7]; a[8]=offB[NB_FS4]; a[9]=offB[NB_DRY];
        run(NHK_reduce,K);
    }

    {
        nhf_host_par K = si_par(p);
        K.c0 = p->N47;
        int *a = K.a;
        a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[NA_WL]; a[4]=offF[NA_VISC]; a[5]=offF[NA_EV];
        a[6]=offF[NA_SRED]; a[7]=offF[NA_DXN]; a[8]=offF[NA_DYN]; a[9]=offF[NA_SGE]; a[10]=offB[NB_F4]; a[11]=offB[NB_WET];
        a[12]=p->A620>0 ? int(offF[NA_TRRO]) : -1;
        a[13]=sred_win[0]; a[14]=sred_win[1]>=0 ? sred_win[1] : p->knox; a[15]=sred_win[2];
        a[16]=sred_win[3]>=0 ? sred_win[3] : p->knoy;
        K.r[0] = p->A621_rho0;
        run(NHK_sred,K);
    }

    be->flush();

    // the log and the gauges of the tracers (the multi-block grid: nhflow_device_mb::tr_log, over all grids)
    if(!tr_mb)
    tr_log(p);
}

void nhflow_device::si_maxima(double &um, double &vm, double &wm, double &hm, double &cadv, double &cvis)
{
    const long nr = long(H0->knox)*NHF_RED;
    std::vector<double> r(8*nr);

    if(bits==64) get<double>(NA_SRED,r.data(),8*nr); else get<float>(NA_SRED,r.data(),8*nr);

    um = vm = wm = hm = 0.0;
    cadv = cvis = 1.0e20;

    for(long q=0; q<nr; ++q)
    {
    um = std::max(um,r[8*q]);
    vm = std::max(vm,r[8*q+1]);
    wm = std::max(wm,r[8*q+2]);
    hm = std::max(hm,r[8*q+3]);
    cadv = std::min(cadv,r[8*q+4]);
    cvis = std::min(cvis,r[8*q+5]);
    }
}

// one pass: the predictor, the face columns, the eta system, its solve, the face discharges and the transport
void nhflow_device::si_pass(lexer *p, int pass)
{
    sipass = pass;

    for(int s=0; s<srk; ++s)
    {
    phase(2);
    si_stage_vel(p,pass,s);
    phase(3);
    si_stage_rhs(p,s);

    // the launches so far start while the host queues the next ones
    if(early())
    be->flush();
    }

    phase(5);
    si_pend(p,pass);
    phase(6);
    si_assemble(p);
    phase(7);

    // the last pass with the non-hydrostatic pressure: eta^{n+1} and phi from the coupled system (nhflow_device_nh.cpp)
    if(cnh && pass>0)
    {
    nh_solve(p);
    return;
    }

    si_solve(p);

    // a curvilinear grid that is not orthogonal: the non-orthogonal part of the gradient of eta^{n+1} with eta of the solve
    if(scvn && pass>0 && !(houx && houy))
    for(int it=0; it<si->cvE_n; ++it)
    {
    si_curv_corr(p,true);
    si_solve(p);
    }

    phase(8);
    si_faces(p);
}

// dry_level: eta of the solve before as the level of the explicit gradient terms (hoE: NA_TLHE)
void nhflow_device::si_dry_level(lexer *p)
{
    nhf_host_par K = si_par(p);
    K.n = int(NS);
    K.form = p->A537==1 ? 1 : 0;
    K.a[0]=offF[NA_TLHE]; K.a[1]=offF[NA_DEP]; K.a[2]=offF[NA_SETI]; K.a[3]=offB[NB_FS4];
    run(NHK_sdry,K);
}

void nhflow_device::si_curv_corr(lexer *p, bool rhs)
{
    si_dry_level(p);

    nhf_host_par H = si_par(p);
    H.si |= 1;

    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    const bool x = dir==1;
    int *k = K.a;
    k[0]=offF[NA_TLHE]; k[1]=offF[x ? NA_SHX : NA_SHY]; k[2]=offF[x ? NA_SALX : NA_SALY]; k[3]=offF[x ? NA_SCX0 : NA_SCY0];
    k[4]=offF[x ? NA_SQXE : NA_SQYE]; k[5]=offF[NA_SGE]; k[6]=offB[x ? NB_FS1 : NB_FS2]; k[7]=offB[NB_FS4]; k[8]=offB[NB_WET];
    run(NHK_scup,K);
    }

    // the right-hand side of the eta system again; the solve starts from the level it had
    if(rhs)
    si_asm_rhs(p,true);
}

// si_stage_vel: the velocities of the stage input of predictor stage s
void nhflow_device::si_stage_vel(lexer *p, int pass, int s)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    const int ins[3][3]  = {{NA_UH0,NA_VH0,NA_WH0},{NA_UH1,NA_VH1,NA_WH1},{NA_UH2,NA_VH2,NA_WH2}};
    const int outs[3][3] = {{NA_UH1,NA_VH1,NA_WH1},{NA_UH2,NA_VH2,NA_WH2},{NA_SUP,NA_SVP,NA_SWP}};

    const int so = (s==srk-1) ? 2 : s;
    const int UHs = ins[s][0], VHs = ins[s][1], WHs = ins[s][2];
    const int UHo = outs[so][0], VHo = outs[so][1], WHo = outs[so][2];

    double a;
    if(srk==2)
    a = s==0 ? 0.0 : 0.5;
    else
    a = s==0 ? 0.0 : (s==1 ? 0.75 : 1.0/3.0);

    // si_stage_vel: the ghost cells of the stage input (the input of stage 0 has them from the first pass)
    if(!(s==0 && pass>0))
    {
    ghost(NG_UH,UHs);
    ghost(NG_VH,VHs);
    pair(UHs,VHs);
    ghost(NG_WH,WHs);
    }

    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    int *k = K.a;
    k[0]=offF[UHs]; k[1]=offF[VHs]; k[2]=offF[WHs]; k[3]=offF[NA_U]; k[4]=offF[NA_V]; k[5]=offF[NA_W];
    k[6]=offF[NA_SWL0]; k[7]=offB[NB_F4]; k[8]=offB[NB_WET];
    k[9]=offF[NA_TLAU]; k[10]=offF[NA_TLAV]; k[11]=offF[NA_TLAW];
    K.r[41] = (stl && s>0) ? ((srk==3 && s==2) ? 0.5 : 1.0)*p->dt : 0.0;
    run(NHK_svel,K);
    }

    ghost(NG_U,NA_U);
    ghost(NG_V,NA_V);
    pair(NA_U,NA_V);
    ghost(NG_W,NA_W);
}

// si_stage_rhs: the advection with the transport, the divergence, the stage update of predictor stage s
void nhflow_device::si_stage_rhs(lexer *p, int s)
{
    si_stage_flux(p,s);
    si_stage_div(p,s);
}

// the fluxes of the faces of a stage (the refined patches take the coarse faces next to them from the fine ones before the
// divergence: nhflow_device_mb)
void nhflow_device::si_stage_flux(lexer *p, int s)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    // si_stage_rhs: the advection with the transport
    {
    nhf_host_par K = H;
    cells(K,-1,H.knox,0,H.knoy,0,H.knoz);
    int *k = K.a;
    k[0]=offF[NA_U]; k[1]=offF[NA_V]; k[2]=offF[NA_W]; k[3]=offF[NA_STX]; k[4]=offF[NA_SHX]; k[5]=offF[NA_CX];
    k[6]=offF[NA_FXU]; k[7]=offF[NA_FXV]; k[8]=offF[NA_FXW]; k[9]=offB[NB_FS1]; k[10]=offB[NB_F1];
    run(NHK_sadvx,K);
    }

    {
    nhf_host_par K = H;
    cells(K,0,H.knox,-1,H.knoy,0,H.knoz);
    int *k = K.a;
    k[0]=offF[NA_U]; k[1]=offF[NA_V]; k[2]=offF[NA_W]; k[3]=offF[NA_STY]; k[4]=offF[NA_SHY]; k[5]=offF[NA_CY];
    k[6]=offF[NA_FYU]; k[7]=offF[NA_FYV]; k[8]=offF[NA_FYW]; k[9]=offB[NB_FS2]; k[10]=offB[NB_F2];
    run(NHK_sadvy,K);
    }

    // the open boundary faces: first-order upwind
    if(sbw>0)
    {
    nhf_host_par K = H;
    K.n = int(sbw*H.knoz);
    int *k = K.a;
    k[0]=offI[NI_SBW]; k[1]=offF[NA_SBN]; k[2]=offF[NA_SBQ]; k[3]=offF[NA_STX]; k[4]=offF[NA_STY]; k[5]=offF[NA_U];
    k[6]=offF[NA_V]; k[7]=offF[NA_W]; k[8]=offF[NA_FXU]; k[9]=offF[NA_FXV]; k[10]=offF[NA_FXW]; k[11]=offF[NA_FYU];
    k[12]=offF[NA_FYV]; k[13]=offF[NA_FYW];
    run(NHK_sadvbc,K);
    }
}

// the divergence of the fluxes and the stage update
void nhflow_device::si_stage_div(lexer *p, int s)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    const int ins[3][3]  = {{NA_UH0,NA_VH0,NA_WH0},{NA_UH1,NA_VH1,NA_WH1},{NA_UH2,NA_VH2,NA_WH2}};
    const int outs[3][3] = {{NA_UH1,NA_VH1,NA_WH1},{NA_UH2,NA_VH2,NA_WH2},{NA_SUP,NA_SVP,NA_SWP}};

    const int so = (s==srk-1) ? 2 : s;
    const int UHs = ins[s][0], VHs = ins[s][1], WHs = ins[s][2];
    const int UHo = outs[so][0], VHo = outs[so][1], WHo = outs[so][2];

    double a;
    if(srk==2)
    a = s==0 ? 0.0 : 0.5;
    else
    a = s==0 ? 0.0 : (s==1 ? 0.75 : 1.0/3.0);

    // si_stage_rhs: the divergence, the stage update
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    K.sa = a;
    K.sal = 1.0-a;
    // A 512 2 on one grid: the horizontal diffusion implicit after the predictor (si_hdiff), not here
    if(hdon)
    K.si &= ~2;
    K.n = int(N);
    int *k = K.a;
    k[0]=offF[NA_FXU]; k[1]=offF[NA_FXV]; k[2]=offF[NA_FXW]; k[3]=offF[NA_FYU]; k[4]=offF[NA_FYV]; k[5]=offF[NA_FYW];
    k[6]=offF[UHs]; k[7]=offF[VHs]; k[8]=offF[WHs]; k[9]=offF[UHo]; k[10]=offF[VHo]; k[11]=offF[WHo];
    k[12]=offF[NA_UH0]; k[13]=offF[NA_VH0]; k[14]=offF[NA_WH0]; k[15]=offF[NA_SWL0]; k[16]=offF[NA_DXN]; k[17]=offF[NA_DYN];
    k[18]=offF[NA_SGE]; k[19]=offF[NA_U]; k[20]=offF[NA_V]; k[21]=offF[NA_W]; k[22]=offF[NA_VISC]; k[23]=offF[NA_EV];
    k[24]=offF[NA_DXP]; k[25]=offF[NA_DYP]; k[26] = fcon ? int(offF[NA_FC]) : -1;
    k[27]=offB[NB_F4]; k[28]=offB[NB_WET]; k[29]=offB[NB_FS4];
    // the HLES split (A 561): the horizontal diffusion with EVH
    if(offF[NA_EVH+1]>offF[NA_EVH])
    k[23]=offF[NA_EVH];
    // the turbulence model (isource, jsource, ksource of si_stage_rhs): [30] KIN (T 33 1, else -1), [31] the extra
    // stresses TQ (-1 none), [32] the constants, the sigma metrics of t^n, the spacings, d->WL (t^n), ks
    k[30] = (tm>0 && p->T33==1) ? int(offF[NA_KIN]) : -1;
    k[31] = tqon ? int(offF[NA_TQ]) : -1;
    k[32] = tm>0 ? int(offF[NA_TC]) : 0;
    k[33]=offF[NA_SGX]; k[34]=offF[NA_SGY]; k[35]=offF[NA_SGZ]; k[36]=offF[NA_DZP]; k[37]=offF[NA_DZN]; k[38]=offF[NA_WL];
    k[39]=offF[NA_KS];
    k[40]=offF[NA_TLFX]; k[41]=offF[NA_TLFY];
    run(NHK_srhs,K);
    }
}

// si_predictor_end, and the density of the last pass (A 620)
void nhflow_device::si_pend(lexer *p, int pass)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    // si_predictor_end: A 512 2, the implicit horizontal diffusion
    if(hdon && svisc)
    {
    phase(4);
    si_hdiff(p);
    phase(5);
    }

    // the cell predictor to the faces
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    int *k = K.a;
    k[0]=offF[NA_SUP]; k[1]=offF[NA_SVP]; k[2]=offF[NA_SUD]; k[3]=offF[NA_SVD]; k[4]=offB[NB_F4]; k[5]=offB[NB_WET];
    run(NHK_spend,K);
    }

    // A 620: the density of the predictor of the tracers with the old transport and its pressure gradient (the last pass; the
    // estimate keeps that of the step before)
    if(pass>0 && p->A620>0 && !tr_mb)
    tr_density(p,H);
}

// si_assemble, si_rhs: the face columns, the open faces, the eta system
void nhflow_device::si_assemble(lexer *p)
{
    si_asm_faces(p);
    si_asm_rhs(p);
}

// si_assemble: the faces and their coefficients (the refined patches match q^E, q^n and the gradient of eta^n of the coarse
// faces next to them before the right-hand side: nhflow_device_mb)
void nhflow_device::si_asm_faces(lexer *p)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    // si_assemble: the x- and y-faces
    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    const bool x = dir==1;
    int *k = K.a;
    k[0]=offF[x ? NA_SHX : NA_SHY]; k[1]=offF[x ? NA_SGMX : NA_SGMY]; k[2]=offF[NA_E0]; k[3]=offF[NA_SWL0];
    k[4]=offF[NA_SUD]; k[5]=offF[NA_SVD]; k[6]=offF[NA_OMF]; k[7]=offF[NA_VISC]; k[8]=offF[NA_EV];
    k[9]=offF[x ? NA_SQAX : NA_SQAY]; k[10]=offF[x ? NA_SRX : NA_SRY]; k[11]=offF[x ? NA_SALX : NA_SALY];
    k[12]=offF[x ? NA_SGX0 : NA_SGY0]; k[13]=offF[x ? NA_SCX0 : NA_SCY0]; k[14]=offF[x ? NA_SQXE : NA_SQYE];
    k[15]=offF[x ? NA_SKX : NA_SKY]; k[16]=offF[x ? NA_SAX : NA_SAY]; k[17]=offF[x ? NA_SQXNS : NA_SQYNS];
    k[18]=offF[x ? NA_SQXN : NA_SQYN]; k[19]=offF[NA_DZN]; k[20]=offF[NA_DZP]; k[21]=offF[NA_SGE];
    k[22]=offB[x ? NB_FS1 : NB_FS2]; k[23]=offB[NB_FS4]; k[24]=offB[NB_WET];
    k[25]=p->A620>0 ? int(offF[x ? NA_TRBFX : NA_TRBFY]) : -1;
    k[26]=offF[x ? NA_TLMX : NA_TLMY]; k[27]=offF[NA_UH0]; k[28]=offF[NA_VH0]; k[29]=offF[NA_TLHC];
    k[30]=offF[sipass>0 ? NA_TLHE : NA_E0];
    if(scvn && sipass>0)
    K.si |= 512;
    k[31]=offF[NA_RZS]; k[32]=offF[NA_RZU]; k[33]=offF[NA_RZV];
    run(NHK_sasm,K);
    }

    // the open boundary faces, bdiag of their cells
    if(sbw>0)
    {
    nhf_host_par K = H;
    K.n = int(sbw);
    int *k = K.a;
    k[0]=offI[NI_SBW]; k[1]=offF[NA_SBN]; k[2]=offF[NA_SBQ]; k[3]=offF[NA_SBF]; k[4]=offF[NA_SHX]; k[5]=offF[NA_SHY];
    k[6]=offF[NA_SGMX]; k[7]=offF[NA_SGMY]; k[8]=offF[NA_SALX]; k[9]=offF[NA_SALY]; k[10]=offF[NA_SAX]; k[11]=offF[NA_SAY];
    k[12]=offF[NA_SQXE]; k[13]=offF[NA_SQYE]; k[14]=offF[NA_SGX0]; k[15]=offF[NA_SGY0]; k[16]=offF[NA_SQAX]; k[17]=offF[NA_SQAY];
    k[18]=offF[NA_SRX]; k[19]=offF[NA_SRY]; k[20]=offF[NA_SUD]; k[21]=offF[NA_SVD]; k[22]=offF[NA_OMF]; k[23]=offF[NA_VISC];
    k[24]=offF[NA_EV]; k[25]=offF[NA_DZN]; k[26]=offF[NA_DZP]; k[27]=offF[NA_UH0]; k[28]=offF[NA_VH0];
    run(NHK_sasmbc,K);
    }

    // (the zones add to bdiag in nhk_srhsw)
    if(szon==2)
    si_copy(p,NS,{NA_SBD,-1});

    if(sbc>0)
    {
    nhf_host_par K = H;
    K.n = int(sbc);
    int *k = K.a;
    k[0]=offI[NI_SBC]; k[1]=offF[NA_SBN]; k[2]=offF[NA_SBD];
    run(NHK_sbcd,K);
    }

}

// si_rhs: the right-hand side of the eta system
void nhflow_device::si_asm_rhs(lexer *p, bool warm)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    {
    nhf_host_par K = H;
    columns(K);
    int *k = K.a;
    k[0]=offF[NA_SRW]; k[1]=offF[NA_SWL0]; k[2]=offF[NA_SQXE]; k[3]=offF[NA_SQYE]; k[4]=offF[NA_SQXNS]; k[5]=offF[NA_SQYNS];
    k[6]=offF[NA_SETI]; k[7]=offF[NA_SE0]; k[8]=offF[NA_DXN]; k[9]=offF[NA_DYN]; k[10]=offF[NA_SGE]; k[11]=offB[NB_FS4];
    k[12]=offF[NA_DEP]; k[13]=offF[NA_RZS]; k[14]=offF[NA_SBD];
    K.ti[10] = bits==32 ? 1 : 0;
    K.ti[11] = (warm || (sipass>0 && si->eta_warm)) ? 1 : 0;
    K.r[54] = 1.0e-6;
    run(NHK_srhsw,K);
    }
}

// the face discharges of t^{n+1}, the transport of the step (the estimate) or of the step (the second pass: si_end_faces)
void nhflow_device::si_faces(lexer *p, bool last)
{
    nhf_host_par H = si_par(p);
    H.si |= 1;

    // the face discharges of t^{n+1} (the estimate: the transport of the step; the second pass: si_end_faces)
    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    const bool x = dir==1;
    int *k = K.a;
    k[0]=offF[x ? NA_SHX : NA_SHY]; k[1]=offF[NA_SETI]; k[2]=offF[x ? NA_SCX0 : NA_SCY0]; k[3]=offF[x ? NA_SGX0 : NA_SGY0];
    k[4]=offF[x ? NA_SQAX : NA_SQAY]; k[5]=offF[x ? NA_SRX : NA_SRY]; k[6]=offF[x ? NA_SKX : NA_SKY];
    k[7]=offF[x ? NA_SQX : NA_SQY]; k[8]=offF[x ? NA_SQXS : NA_SQYS]; k[9]=offF[NA_DZN]; k[10]=offF[NA_SGE];
    k[11]=offB[x ? NB_FS1 : NB_FS2];
    // the discharges of phi (the estimate: those of the step before), the change of eta of the coupled system
    k[12]=cnh ? int(offF[x ? NA_CNX : NA_CNY]) : -1; k[13]=offF[NA_SE0]; k[14]=offF[NA_CDE];
    k[15]=offF[NA_RZS];
    if(cnh && sipass>0)
    K.si |= 128;
    run(NHK_sfup,K);
    }

    if(sbw>0)
    {
    nhf_host_par K = H;
    K.n = int(sbw);
    int *k = K.a;
    k[0]=offI[NI_SBW]; k[1]=offF[NA_SBN]; k[2]=offF[NA_SBQ]; k[3]=offF[NA_SBF]; k[4]=offF[NA_SHX]; k[5]=offF[NA_SHY];
    k[6]=offF[NA_SGX0]; k[7]=offF[NA_SGY0]; k[8]=offF[NA_SQAX]; k[9]=offF[NA_SQAY]; k[10]=offF[NA_SRX]; k[11]=offF[NA_SRY];
    k[12]=offF[NA_SQX]; k[13]=offF[NA_SQY]; k[14]=offF[NA_SQXS]; k[15]=offF[NA_SQYS]; k[16]=offF[NA_SETI]; k[17]=offF[NA_DZN];
    k[18]=offF[NA_SE0];
    K.form = last ? 1 : 0;
    if(cnh && sipass>0)
    K.si |= 128;
    run(NHK_sfupbc,K);
    }

    {
    nhf_host_par K = H;
    K.n = int(N);
    K.form = 1;
    int *k = K.a;
    k[1]=offF[NA_STX]; k[2]=offF[NA_SQX]; k[3]=offF[NA_SQXN]; k[4]=offF[NA_STY]; k[5]=offF[NA_SQY]; k[6]=offF[NA_SQYN];
    run(NHK_scopy,K);
    }
}

// the eta system on the host: si_eta2D::solve_wetdry of the CPU object with ax, ay, rhsW, bdiag, etaI of the device
void nhflow_device::si_solve(lexer *p)
{
    std::string err;

    // the whole solve on the GPU (si_gsolve); the host's rows if it cannot run or fails
    if(srmg!=nullptr && sgstate==0)
    si_glists(p);

    if(sgstate==1)
    {
        const double tg = si_now();
        int dry = 0, passes = 0;
        if(si_gsolve(p,p->A537==1 ? 20 : 1,dry,passes))
        {
        ++ssolves;
        swd += passes;
        ssolve_t += si_now()-tg;
        return;
        }

        sgstate = -1;
        if(p->mpirank==0)
        cout<<"NHFLOW device: the eta solve on the GPU alone stopped, the rows on the host from now on: "<<sgmsg<<endl;
    }

    be->sync(err);
    ++nsync;

    const double t0 = si_now();

    auto get2 = [&](int a, double *v){ if(bits==64) get<double>(a,v,NS); else get<float>(a,v,NS); };
    auto put2 = [&](int a, const double *v){ if(bits==64) put<double>(a,v,NS); else put<float>(a,v,NS); };

    get2(NA_SAX,si->ax.V);
    get2(NA_SAY,si->ay.V);
    get_rhsw(si->rhsW.V,sd->depth.V);
    get2(NA_SBD,si->bdiag.V);
    get2(NA_SETI,si->etaI.V);

    int wd = 0, it;

    if(srmg!=nullptr)
    it = si_wetdry(p,p->A537==1 ? 20 : 1,wd);

    else
    {
    if(si->psolv2D==nullptr)
    si->psolv2D = si->new_solver2D(p,spgc);

    it = si->psi->solve_wetdry(p,spgc,si->psolv2D,si->ax,si->ay,si->rhsW,sd->depth,si->bdiag,si->etaI,p->A537==1 ? 20 : 1,wd);
    siters += si->psi->iter;
    }

    put2(NA_SETI,si->etaI.V);

    ++ssolves;
    swd += it;
    ssolve_t += si_now()-t0;
}

// the lists of si_gsolve: the cells of the slice (SLICELOOP4) with their place in level 0 of srmg, the faces towards
// cells outside the domain, the face factors of si_eta2D::assemble; the table of nhk_krows (one grid)
bool nhflow_device::si_glists(lexer *p)
{
    sgstate = -1;

    if(const char *g = getenv("REEF3D_NHFLOW_DEVICE_GSOLVE"))
    if(atoi(g)==0)
    {
    sgmsg = "REEF3D_NHFLOW_DEVICE_GSOLVE=0";
    return false;
    }

    if(!sgalloc || srmg==nullptr || bits!=32 || offF[NA_SGF+1]-offF[NA_SGF]<4*NS || offI[NI_SGE+1]-offI[NI_SGE]<9*NS+8)
    {
    sgmsg = "no memory for the lists";
    return false;
    }

    if(si->psi->stor!=nullptr)
    {
    sgmsg = "the storage coefficient of VRANS";
    return false;
    }

    float *Ff = (float*)F;
    int *E = I + offI[NI_SGE];
    unsigned char *A = (unsigned char*)srmg->arr(0,RMG_ACT);
    int i,j;
    sgn = 0;

    auto lij = [&](int a, int b){ return (a-p->imin)*p->jmax + (b-p->jmin); };

    SLICELOOP4
    {
        const int c = lij(i,j);
        const long rr = (i+1)*srmgsi + ((i+j)&1)*srmghh + ((j+1)>>1);
        int mask = 0;
        if(p->flagslice4[lij(i+1,j)]<0) mask |= 1;
        if(p->flagslice4[lij(i-1,j)]<0) mask |= 2;
        if(p->flagslice4[lij(i,j+1)]<0) mask |= 4;
        if(p->flagslice4[lij(i,j-1)]<0) mask |= 8;

        E[4*sgn]   = 0;
        E[4*sgn+1] = c;
        E[4*sgn+2] = int(rr);
        E[4*sgn+3] = mask;

        double fn, fs, fw=0.0, fe=0.0;
        fn = fs = 1.0/p->DXN[i+p->marge];
        if(p->j_dir==1)
        fw = fe = 1.0/p->DYN[j+p->marge];

        if(p->geo_curv==1)
        {
        const double a = p->AREA2D[c];
        fn = p->LEN1[c]/a;
        fs = p->LEN1[lij(i-1,j)]/a;
        fw = p->LEN2[c]/a;
        fe = p->LEN2[lij(i,j-1)]/a;
        }

        float *f = Ff + offF[NA_SGF] + 4*sgn;
        f[0] = float(fn);
        f[1] = float(fs);
        f[2] = float(fw);
        f[3] = float(fe);
        Ff[offF[NA_SGW]+sgn] = 1.0f;
        A[rr] = 1;
        ++sgn;
    }

    // the neighbours of every cell among the cells (the dry islands on the device), -1 none
    {
        std::vector<int> map(size_t(NS),-1);
        long e = 0;
        SLICELOOP4
        map[lij(i,j)] = int(e++);
        int *nb = E + 4*NS + 8;
        e = 0;
        SLICELOOP4
        {
        nb[4*e]   = map[lij(i+1,j)];
        nb[4*e+1] = map[lij(i-1,j)];
        nb[4*e+2] = p->j_dir==1 ? map[lij(i,j+1)] : -1;
        nb[4*e+3] = p->j_dir==1 ? map[lij(i,j-1)] : -1;
        ++e;
        }
    }

    int *t = E + 4*NS;
    t[0] = int(offF[NA_SETI]);
    t[1] = int(offF[NA_SAX]);
    t[2] = int(offF[NA_SAY]);
    t[3] = int(offF[NA_SBD]);
    t[4] = int(offF[NA_SRW]);
    t[5] = int(offF[NA_DEP]);
    t[6] = p->jmax;
    t[7] = 0;

    sgstate = 1;
    return true;
}

// si_wetdry on the GPU alone: every pass the rows and the residual of the start (nhk_krows), the hierarchy coarsened, the
// Krylov solve to stol (as si_rmgsolve), eta += the correction (nhk_kupd); with the wetting and drying iteration the host
// waits after each pass, reads eta and sets the new wet pattern (si_eta2D::wd_update with the dry islands), which the rows of
// the next pass read.  false: the solve failed before it changed eta in this pass (the host's solve takes over)
bool nhflow_device::si_gsolve(lexer *p, int itmax, int &dry, int &passes)
{
    si_eta2D *ps = si->psi;
    float *Ff = (float*)F;
    const int *E = I + offI[NI_SGE];
    std::string err;
    int i,j;

    auto boff = [&](int a){ return int((char*)srmg->arr(0,a) - (char*)B); };

    passes = 0;
    long its = 0;
    bool whost = false;                     // the host has the arrays of this solve (the dry islands on the host)
    static const bool wdhost = getenv("REEF3D_NHFLOW_DEVICE_WDHOST")!=nullptr;   // the pattern of every pass by the host (a check)

    // the first pass starts from an all wet pattern: the first solve and without the pattern of the solve before, or if that was
    const long pw = offF[NA_SGW], pw0 = pw + NS, pp = pw + 2*NS, pc = pp + 2*(NS/256+2);

    // (the first solve after a restart: the pattern of the checkpoint)
    bool back = false;

    if(sgsolves==0 && ps->wd_back)
    {
        for(long e=0; e<sgn; ++e)
        {
        const double v = ps->wd_state()[E[4*e+1]];
        Ff[pw+e] = float(v);
        back = back || v>0.0;
        }

        ps->wd_back = false;
    }

    const bool warm = ps->wd_warm && (sgsolves>0 || back);
    bool wetstart = !warm || sgallwet;


    // eta += the correction of the solve; go 1: queued behind the solve, it runs only if the solve has stopped (nhf_kgo)
    auto gate = [&](nhf_host_par &K, int go)
    {
        K.ti[1] = go;
        K.a[19] = go==1 ? int((const char*)srmg->krylov_done() - (const char*)B) : 0;
        K.a[20] = go==1 ? int((const char*)srmg->krylov_norm() - (const char*)B) : 0;
    };

    auto update = [&](int go)
    {
        nhf_host_par K = *H0;
        K.n = int(sgn);
        int *a = K.a;
        a[0] = int(offI[NI_SGE]);
        a[3] = int(offI[NI_SGE] + 4*NS);
        a[4] = boff(RMG_U);
        gate(K,go);
        run(NHK_kupd,K);
    };

    // the new wet pattern on the device (nhk_kwd), the dry islands reached from their exits (nhk_kseed, nhk_kreach), the counts
    auto pattern = [&](int go)
    {
        const int nps = int((sgn+255)/256);
        nhf_host_par K = *H0;
        K.n = int(sgn);
        int *a = K.a;
        a[0] = int(offI[NI_SGE]); a[2] = int(pw); a[3] = int(offI[NI_SGE] + 4*NS); a[11] = int(pw0);
        a[12] = int(offI[NI_SGE] + 4*NS + 8); a[13] = int(offI[NI_SGE] + 8*NS + 8);
        a[14] = int(pp); a[15] = 256; a[16] = int(sgn); a[17] = int(pc); a[18] = nps;
        gate(K,go);
        run(NHK_kwd,K);
        run(NHK_kseed,K);
        for(int sw=0; sw<8; ++sw)
        run(NHK_kreach,K);
        K.n = nps;
        run(NHK_kcnt,K);
        K.n = 1;
        run(NHK_ksum,K);
    };

    for(int pass=0; pass<itmax; ++pass)
    {
        {
        nhf_host_par K = *H0;
        K.n = int(sgn);
        int *a = K.a;
        a[0] = int(offI[NI_SGE]);
        a[1] = int(offF[NA_SGF]);
        a[2] = int(offF[NA_SGW]);
        a[3] = int(offI[NI_SGE] + 4*NS);
        for(int c=0; c<5; ++c)
        a[4+c] = boff(RMG_P+c);
        a[9] = boff(RMG_F);
        a[10] = boff(RMG_KT);
        K.ti[0] = (pass==0 && !warm) ? 1 : 0;
        run(NHK_krows,K);
        }

        before_solve();

        srmg->coarsen(srmglev);
        const int kb = pass>0 ? 2 : ((sipass>0 && si->eta_warm) ? 1 : 0);
        srmg->set_batch(int(sdbatch[kb]));
        double rel = 1.0;
        // the stop: the residual of the start reduced to stol, or N 44 |b| (the CPU's stop) if that is more
        // the second pass of the step and the later passes of the wetting and drying start closer to their solution: they
        // stop at the residual of the first solve of the step
        const bool first = pass==0 && (sipass==0 || !si->eta_warm);
        srmg->set_floor(sgfloor ? float(p->N44) : 0.0f,RMG_KT);
        srmg->set_target(first || !si->eta_warm ? 0.0f : float(stol*sgr0));
        // one queue: the update and the wet pattern on their way behind the iterations, one wait for all (not where the host
        // decides after the solve that the pattern stays all wet: si_allwet reads eta before the update)
        const bool behind = qshare && itmax>1 && !wetstart;
        if(behind)
        srmg->set_after([&](){ update(1); pattern(1); be->flush(); });
        const int it = srmg->krylov_gpu(srmglev,spre,spost,0,16,1,stol,200,rel);
        srmg->set_after(nullptr);
        const bool sent = behind && *srmg->krylov_done()!=0.0f;
        srmg->set_floor(0.0f);
        srmg->set_target(0.0f);
        sdbatch[kb] = srmg->batch();
        const double r0 = srmg->krylov_start();
        if(first)
        sgr0 = r0;

        if(!srmg->sync(err) || !(rel==rel) || std::isinf(rel))
        {
        ++sgfail;
        sgmsg = "the Krylov solve failed ("+(err.empty() ? std::string("not finite") : err)+")";
        return false;
        }

        ++sdsolves;
        sditers += it;
        siters += it;
        its += it;
        // (relative to the start of the first solve of the step)
        sdworst = MAX(sdworst,(sgr0>0.0 && r0<sgr0) ? rel*r0/sgr0 : rel);

        // every cell was wet and the lowest water depth with the lowest correction stays above 1 mm: the pattern does not change,
        // no kernels of the pattern and no wait for them (eta and the correction are in the memory of the host as well)
        const bool quick = itmax>1 && wetstart && !wdhost && si_allwet(boff(RMG_U));
        wetstart = false;

        if(!sent)
        update(0);

        ++passes;
        ++sgpasses;

        if(itmax==1)
        break;

        if(quick)
        {
        ++sgquick;
        ++sgsolves;
        dry = 0;
        sgallwet = true;
        return true;
        }

        // the new wet pattern on the device, its counts; the host waits for the counts and settles the dry islands itself where
        // a dry row was not reached
        if(!sent)
        pattern(0);
        be->sync(err);
        ++nsync;

        int change = int(Ff[pc]+0.5f);

        if(Ff[pc+1]>0.5f || wdhost)
        {
            // the host's wd_update with the dry islands, the changes against the device's pattern of the pass before
            if(!whost)
            {
            ps->wd_start(p);
            get<float>(NA_SAX,si->ax.V,NS);
            get<float>(NA_SAY,si->ay.V,NS);
            get<float>(NA_SBD,si->bdiag.V,NS);
            get_rhsw(si->rhsW.V,sd->depth.V);
            ps->wd_rows(p,si->rhsW,sd->depth,si->bdiag,0.0);
            whost = true;
            }

            get<float>(NA_SETI,si->etaI.V,NS);
            ps->wd_update(p,si->ax,si->ay,si->bdiag,si->etaI,sd->depth);
            ++sgwdhost;

            change = 0;
            long e = 0;
            SLICELOOP4
            {
            const double v = ps->wd_pattern(i,j);
            if((Ff[pw0+e]>0.5f) != (v>0.5))
            ++change;
            Ff[pw+e] = float(v);
            ++e;
            }
        }

        if(change==0)
        break;
    }

    (void)E;
    dry = 0;
    if(itmax>1)
    for(long e=0; e<sgn; ++e)
    if(Ff[offF[NA_SGW]+e]<0.5f)
    ++dry;

    sgallwet = itmax>1 && dry==0;
    ++sgsolves;
    return true;
}

// si_gsolve: eta + depth + the correction of the solve above 1 mm in every cell, from the least depth and the least correction
// (byte offset ub in B, level 0; 0 at the places that are no cell)
bool nhflow_device::si_allwet(long ub) const
{
    static const bool off = getenv("REEF3D_NHFLOW_DEVICE_QUICKWET")!=nullptr && atoi(getenv("REEF3D_NHFLOW_DEVICE_QUICKWET"))==0;
    if(off)
    return false;

    const float *Ff = (const float*)F;
    const float *U = (const float*)((const char*)B + ub);
    const float *eta = Ff + offF[NA_SETI], *dep = Ff + offF[NA_DEP];
    const int *E = I + offI[NI_SGE];

    float hm = 1.0e30f;
    for(long e=0; e<sgn; ++e)
    {
    const float h = eta[E[4*e+1]] + dep[E[4*e+1]];
    hm = h<hm ? h : hm;
    }

    if(!(hm>1.0e-3f))
    return false;

    // the least correction, 8 lanes
    float um[8] = {0.0f};
    const long nu = srmgsk;
    long r = 0;
    for(; r+8<=nu; r+=8)
    for(int m=0; m<8; ++m)
    um[m] = U[r+m]<um[m] ? U[r+m] : um[m];
    float u = 0.0f;
    for(; r<nu; ++r)
    u = U[r]<u ? U[r] : u;
    for(int m=0; m<8; ++m)
    u = um[m]<u ? um[m] : u;

    return hm + u > 1.0e-3f;
}

// si_eta2D::solve_wetdry with the linear solves on the device: the wet pattern, its rows and the dry islands on the host
// (si_eta2D), the correction of the guess by the REEFMG device hierarchy of one layer
int nhflow_device::si_wetdry(lexer *p, int itmax, int &dry)
{
    si_eta2D *ps = si->psi;
    double pdry = 0.0;
    int done = 0, i, j;
    std::vector<double> e0(NS);

    ps->wd_start(p);

    for(int it=0; it<itmax; ++it)
    {
        ps->wd_rows(p,si->rhsW,sd->depth,si->bdiag,pdry);

        for(long q=0; q<NS; ++q)
        e0[q] = si->etaI.V[q];

        si_rmgsolve(p,ps->wd_rhs(),si->etaI,ps->wd_react());

        if(pdry==0.0)
        {
            bool bad = false;

            SLICELOOP4
            if(!std::isfinite(si->etaI(i,j)))
            bad = true;

            if(bad)
            {
            for(long q=0; q<NS; ++q)
            si->etaI.V[q] = e0[q];

            pdry = 1.0e-6;

            if(p->mpirank==0)
            cout<<"SI eta: singular wetting and drying system (dry cells connected only among themselves), solved again with regular dry rows"<<endl;

            ps->wd_rows(p,si->rhsW,sd->depth,si->bdiag,pdry);
            si_rmgsolve(p,ps->wd_rhs(),si->etaI,ps->wd_react());
            }
        }

        ++done;

        if(itmax==1)
        break;

        if(ps->wd_update(p,si->ax,si->ay,si->bdiag,si->etaI,sd->depth)==0)
        break;
    }

    dry = 0;

    SLICELOOP4
    if(ps->wd_pattern(i,j)<0.5)
    ++dry;

    return done;
}

// r eta - div(a_f grad_f eta) = rhs (si_eta2D::build) by the REEFMG device: the rows into level 0, the residual of the guess
// as the right-hand side, BiCGStab with V-cycles in single precision for the correction
void nhflow_device::si_rmgsolve(lexer *p, slice &rhs, slice &eta, slice &r)
{
    si_eta2D *ps = si->psi;
    ps->build(p,si->ax,si->ay,rhs,eta,r);

    const matrix2D &M = ps->mat();
    const vec2D &b = ps->rhsv();

    float *G[5];
    for(int m=0; m<5; ++m)
    G[m] = (float*)srmg->arr(0,RMG_P+m);
    float *Ff = (float*)srmg->arr(0,RMG_F);
    float *U = (float*)srmg->arr(0,RMG_U);
    unsigned char *A = (unsigned char*)srmg->arr(0,RMG_ACT);

    int i,j;
    int n = 0;
    double bn = 0.0, rn = 0.0, bb = 0.0;

    SLICELOOP4
    {
        const long rr = (i+1)*srmgsi + ((i+j)&1)*srmghh + ((j+1)>>1);

        const double res = b.V[n] - (M.p[n]*eta(i,j) + M.n[n]*eta(i+1,j) + M.s[n]*eta(i-1,j)
                                   + M.w[n]*eta(i,j+1) + M.e[n]*eta(i,j-1));

        G[0][rr] = float(M.p[n]);
        G[1][rr] = float(M.n[n]);
        G[2][rr] = float(M.s[n]);
        G[3][rr] = float(M.w[n]);
        G[4][rr] = float(M.e[n]);
        Ff[rr] = float(res);
        A[rr] = 1;
        bn = MAX(bn,fabs(res));
        rn += res*res;
        bb += b.V[n]*b.V[n];
        ++n;
    }

    // nothing to correct
    if(bn==0.0)
    return;

    std::string err;
    srmg->coarsen(srmglev);
    srmg->set_batch(int(sdbatch[0]));
    double rel = 1.0;
    const double tl = sgfloor && rn>0.0 ? MAX(stol,p->N44*sqrt(bb/rn)) : stol;
    const int it = srmg->krylov_gpu(srmglev,spre,spost,0,16,1,tl,200,rel);
    sdbatch[0] = srmg->batch();

    if(!srmg->sync(err))
    cout<<"NHFLOW device: the eta solve failed: "<<err<<endl;

    ++sdsolves;
    sditers += it;
    siters += it;
    sdworst = MAX(sdworst,rel);

    SLICELOOP4
    {
        const long rr = (i+1)*srmgsi + ((i+j)&1)*srmghh + ((j+1)>>1);
        eta(i,j) += double(U[rr]);
    }
}

std::string nhflow_device::si_info() const
{
    if(si==nullptr || ssolves==0)
    return "";

    std::ostringstream s;
    s<<"semi-implicit step: "<<ssolves<<" eta solves "<<(srmg!=nullptr ? "(the Newton iteration on the host, the linear solves on "+srmg->name()+", BiCGStab with V-cycles in single precision to "+std::to_string(stol)+", the worst "+std::to_string(sdworst)+")" : "on the host")<<", "<<double(siters)/double(ssolves)<<" iterations and "
     <<double(swd)/double(ssolves)<<" wetting and drying iterations each, "<<1000.0*ssolve_t/double(ssolves)<<" ms each";
    if(sgsolves>0)
    s<<"; "<<sgsolves<<" of the solves on the GPU alone (the rows on the device, "<<double(sgpasses)/double(sgsolves)<<" passes each, "
     <<sgn<<" cells, "<<spre<<"/"<<spost<<" sweeps, the wet pattern on the device, "<<sgquick<<" passes all wet without it, "<<sgwdhost
     <<" passes whose dry islands the host settled; "<<double(srmg->krylov_queued())/double(MAX(sdsolves,1L))<<" iterations queued and "
     <<double(srmg->krylov_polls())/double(MAX(sdsolves,1L))<<" waits per Krylov solve)";
    if(sgstate<0 && !sgmsg.empty() && srmg!=nullptr)
    s<<"; the solve on the GPU alone off: "<<sgmsg;
    if(csolves>0)
    s<<"\nNHFLOW device: "<<nh_info();
    if(hdcalls>0)
    s<<"; the implicit horizontal diffusion (A 512 2) on the device: "<<hdcalls<<" solves, "<<double(hdits)/double(hdcalls)
     <<" CG iterations and "<<double(hdsyncs)/double(hdcalls)<<" waits each";
    if(phmode>0)
    {
    static const char *const pn[12] = {"turbulence","si_begin","stage velocities","stage rhs","hdiff (A 512 2)","pend","assemble","eta solve","faces","corrector","si_end","reduce"};
    const double ns = double(std::max(ssolves/2,1L));
    s<<"\nNHFLOW device: the parts of the step (REEF3D_NHFLOW_DEVICE_PHASES "<<phmode<<(phmode>=2 ? ", a wait at every part" : ", the host's time")
     <<"), ms per step (busy: the NHFLOW kernels, without the REEFMG solves), waits per step:";
    for(int m=0; m<12; ++m)
    s<<"\n    "<<pn[m]<<": "<<1000.0*pht[m]/ns<<" ms, busy "<<1000.0*phb[m]/ns<<" ms, "<<double(phs[m])/ns<<" waits";
    }
    return s.str();
}

// ---------------------------------------------------------------------------------------------------------------------
// REEF3D_NHFLOW_DEVICE_CHECK: the arrays of the last pass against the CPU object
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::si_check(lexer *p, fdm_nhf *d, std::vector<std::pair<std::string,double>> &res)
{
    if(si==nullptr)
    return;

    std::string err;
    be->sync(err);

    int i,j,k;
    const bool where = getenv("REEF3D_NHFLOW_DEVICE_CHECK_WHERE")!=nullptr;

    // the coupled system over several grids: the columns around a grid carry the solution of the columns they stand for in eta
    // and phi only; compared are the own columns (cown) and their faces
    auto other = [&](int a, long q)
    {
        if(cown.empty() || cown[q])
        return false;
        const bool xf = a==NA_SQX || a==NA_STX || a==NA_CNX || a==NA_SQXS, yf = a==NA_SQY || a==NA_STY || a==NA_CNY || a==NA_SQYS;
        return !((xf && cown[q+p->jmax]) || (yf && cown[q+1]));
    };

    auto cmp2 = [&](const char *name, int a, const double *c, int i1, int j1)
    {
        std::vector<double> v(NS);
        if(bits==64) get<double>(a,v.data(),NS); else get<float>(a,v.data(),NS);
        double m=0.0;
        int mi=0, mj=0;

        for(i=0; i<i1; ++i)
        for(j=0; j<j1; ++j)
        if(!other(a,IJ) && nhf_cdiff(v[IJ],c[IJ])>m)
        {
        m = nhf_cdiff(v[IJ],c[IJ]);
        mi=i; mj=j;
        }

        if(where && m>0.0)
        {
        i=mi; j=mj;
        cout<<"   "<<name<<" at "<<i<<" "<<j<<": device "<<v[IJ]<<" CPU "<<c[IJ]<<endl;
        }

        res.push_back(std::make_pair(std::string(name),m));
    };

    std::vector<double> full(std::max<size_t>(size_t(si->fN),size_t(N)),0.0);

    auto cmp3p = [&](const char *name, int a, const double *cp, int i1, int j1, bool priv)
    {
        const double *c = cp;
        if(priv)
        {
        std::fill(full.begin(),full.end(),0.0);
        si->lget(p,cp,full.data());
        c = full.data();
        }

        std::vector<double> v(N);
        if(bits==64) get<double>(a,v.data(),N); else get<float>(a,v.data(),N);
        double m=0.0;
        int mi=0, mj=0, mk=0;

        for(i=0; i<i1; ++i)
        for(j=0; j<j1; ++j)
        for(k=0; k<p->knoz; ++k)
        if(!other(a,IJ) && nhf_cdiff(v[IJK],c[IJK])>m)
        {
        m = nhf_cdiff(v[IJK],c[IJK]);
        mi=i; mj=j; mk=k;
        }

        if(where && m>0.0)
        {
        i=mi; j=mj; k=mk;
        cout<<"   "<<name<<" at "<<i<<" "<<j<<" "<<k<<": device "<<v[IJK]<<" CPU "<<c[IJK]<<" (WL "<<d->WL(i,j)<<", wet "<<p->wet[IJ]<<", flag "<<p->flag4[IJK]<<")"<<endl;
        }

        res.push_back(std::make_pair(std::string(name),m));
    };

    auto cmp3 = [&](const char *name, int a, const double *c, int i1, int j1){ cmp3p(name,a,c,i1,j1,false); };
    auto cmp3s = [&](const char *name, int a, const double *c, int i1, int j1){ cmp3p(name,a,c,i1,j1,true); };

    const int iu = p->knox-p->ulast;
    const int jv = p->knoy-p->vlast;

    // the state of t^{n+1}
    cmp3("UH",NA_UH0,d->UH,p->knox,p->knoy);
    cmp3("VH",NA_VH0,d->VH,p->knox,p->knoy);
    cmp3("WH",NA_WH0,d->WH,p->knox,p->knoy);
    cmp3("U",NA_U,d->U,p->knox,p->knoy);
    cmp3("V",NA_V,d->V,p->knox,p->knoy);
    cmp3("W",NA_W,d->W,p->knox,p->knoy);
    cmp2("eta",NA_E0,d->eta.V,p->knox,p->knoy);
    cmp2("WL",NA_WL,d->WL.V,p->knox,p->knoy);
    cmp2("detadt",NA_DET,d->detadt.V,p->knox,p->knoy);

    {
    std::vector<double> v(NF);
    if(bits==64) get<double>(NA_OMF,v.data(),NF); else get<float>(NA_OMF,v.data(),NF);
    double m=0.0;
    int mi=0, mj=0, mk=0;
    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    for(k=0; k<=p->knoz; ++k)
    if(p->flag7[FIJK]>0 && nhf_cdiff(v[FIJK],d->omegaF[FIJK])>m)
    {
    m = nhf_cdiff(v[FIJK],d->omegaF[FIJK]);
    mi=i; mj=j; mk=k;
    }
    if(where && m>0.0)
    {
    i=mi; j=mj; k=mk;
    cout<<"   omega at "<<i<<" "<<j<<" "<<k<<": device "<<v[FIJK]<<" CPU "<<d->omegaF[FIJK]<<endl;
    }
    res.push_back(std::make_pair(std::string("omega"),m));
    }

    {
    int nw=0;
    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    if(p->flagslice4[IJ]>0 && int(B[offB[NB_WET]+IJ])!=(p->wet[IJ]!=0 ? 1 : 0))
    {
    if(where && nw==0)
    cout<<"   wet at "<<i<<" "<<j<<": device "<<int(B[offB[NB_WET]+IJ])<<" CPU "<<p->wet[IJ]<<" WL "<<d->WL(i,j)<<" flag "<<p->flagslice4[IJ]<<endl;
    ++nw;
    }
    res.push_back(std::make_pair(std::string("wet flags differ"),double(nw)));
    }

    // the intermediate arrays of the last pass
    cmp2("Hx",NA_SHX,si->Hx.V,iu,p->knoy);
    cmp2("Hy",NA_SHY,si->Hy.V,p->knox,jv);
    cmp2("gmx",NA_SGMX,si->gmx.V,iu,p->knoy);
    cmp2("gx0",NA_SGX0,si->gx0.V,iu,p->knoy);
    cmp2("cx0",NA_SCX0,si->cx0.V,iu,p->knoy);
    cmp2("alx",NA_SALX,si->alx.V,iu,p->knoy);
    cmp2("ax",NA_SAX,si->ax.V,iu,p->knoy);
    cmp2("ay",NA_SAY,si->ay.V,p->knox,jv);
    cmp2("qxE",NA_SQXE,si->qxE.V,iu,p->knoy);
    {
    // single precision: rhsW - depth on the device
    std::vector<double> rw(NS);
    for(long q=0; q<NS; ++q)
    rw[q] = si->rhsW.V[q] - (bits==32 ? sd->depth.V[q] : 0.0);
    cmp2("rhsW",NA_SRW,rw.data(),p->knox,p->knoy);
    }
    cmp2("etaI",NA_SETI,si->etaI.V,p->knox,p->knoy);
    cmp3s("UHD",NA_SUD,si->UHD,p->knox,p->knoy);
    cmp3s("QAx",NA_SQAX,si->QAx,iu,p->knoy);
    cmp3s("Rx",NA_SRX,si->Rx,iu,p->knoy);
    cmp3s("Qx",NA_SQX,si->Qx,iu,p->knoy);
    cmp3s("Tx",NA_STX,si->Tx,iu,p->knoy);
    cmp3s("Ty",NA_STY,si->Ty,p->knox,jv);

    if(stl)
    {
    cmp3s("accU",NA_TLAU,si->accU,p->knox,p->knoy);
    cmp3s("accV",NA_TLAV,si->accV,p->knox,p->knoy);
    cmp3s("accW",NA_TLAW,si->accW,p->knox,p->knoy);
    cmp2("hMx",NA_TLMX,si->hMx.data(),iu,p->knoy);
    cmp2("hMy",NA_TLMY,si->hMy.data(),p->knox,jv);
    if(p->geo_curv!=1 || houx)
    cmp2("hoC",NA_TLHC,si->hoC.V,p->knox,p->knoy);
    }

    if(cnh)
    {
    cmp2("nWLh",NA_CWH,si->nWLh.data(),p->knox,p->knoy);
    cmp3s("WHS",NA_CWS,si->WHS,p->knox,p->knoy);
    cmp3s("PHI",NA_CPH,si->PHI,p->knox,p->knoy);
    cmp3s("NQx",NA_CNX,si->NQx,iu,p->knoy);
    cmp3s("NQy",NA_CNY,si->NQy,p->knox,jv);
    }

    // the turbulence model
    if(tm>0)
    {
    cmp3("KIN",NA_KIN,tkin,p->knox,p->knoy);
    cmp3("EPS",NA_EPS,teps,p->knox,p->knoy);
    cmp3("EV",NA_EV,d->EV,p->knox,p->knoy);
    if(d->EVH!=nullptr && offF[NA_EVH+1]>offF[NA_EVH])
    cmp3("EVH",NA_EVH,d->EVH,p->knox,p->knoy);
    }

    // the tracers and the density
    if(tnt>0)
    {
    cmp3("SALT",NA_TRC0,d->SALT,p->knox,p->knoy);
    if(tnt>1)
    cmp3("TEMP",NA_TRC1,d->TEMP,p->knox,p->knoy);
    }

    if(p->A620>0)
    {
    {
    std::vector<double> ro(d->RO,d->RO+N);
    for(double &x : ro)
    x -= tr_ro0(p);
    cmp3("RO",NA_TRRO,ro.data(),p->knox,p->knoy);
    }
    cmp3("BFx",NA_TRBFX,si->BFx,iu,p->knoy);
    cmp3("BFy",NA_TRBFY,si->BFy,p->knox,jv);
    cmp3("Bx",NA_TRBX,si->Bx,p->knox,p->knoy);
    }

    if(tr_kv(p))
    {
    cmp3("KV",NA_TRKV,si->KV,p->knox,p->knoy);
    cmp3("EV",NA_EV,d->EV,p->knox,p->knoy);
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// A 512 2 on one grid (nhflow_momentum_SI::hdiffusion_implicit): the horizontal diffusion of the predictor along the layers,
// one system per component and layer, Jacobi-preconditioned CG with the scalars of every system on the device.  The
// iterations go in batches (the length of the last solve), each followed by one wait for the stop flags of the systems; a
// system that has stopped makes no more changes, so the iterations past the stop of all only cost their launches
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::si_hdiff(lexer *p)
{
    nhf_host_par H = si_par(p);
    const int K = p->knoz;
    const long nc = long(p->knox)*p->knoy;

    // the ghost cells of the vectors stay 0 (the CPU's arrays outside SLICELOOP4)
    if(!hdzero)
    {
    si_copy(p,3*N,{NA_HDX,-1, NA_HDP,-1, NA_HDR,-1, NA_HDA,-1});
    si_copy(p,2*N,{NA_HDF,-1});
    hdzero = true;
    }

    int *a = H.a;
    a[0]=offF[NA_HDX]; a[1]=offF[NA_HDR]; a[2]=offF[NA_HDP]; a[3]=offF[NA_HDA]; a[4]=offF[NA_HDF]; a[5]=offF[NA_HDD];
    a[6]=offF[NA_HDS]; a[7]=offF[NA_HDPS]; a[8]=offF[NA_SGE]; a[9]=offF[NA_SWL0]; a[10]=offF[NA_VISC];
    a[11] = offF[NA_EVH+1]>offF[NA_EVH] ? int(offF[NA_EVH]) : int(offF[NA_EV]);
    a[12]=offF[NA_SUP]; a[13]=offF[NA_SVP]; a[14]=offF[NA_SWP];
    a[16]=offB[NB_FS4]; a[17]=offB[NB_WET]; a[18]=offB[NB_FS1]; a[19]=offB[NB_FS2];
    a[20]=int(N); a[21]=hdnc; a[22]=hdns; a[23]=hdnblk;
    H.r[0] = p->N44*p->N44;

    auto cellsrun = [&](int kernel, int mode)
    {
        nhf_host_par Q = H;
        Q.n = int(nc*K);
        Q.a[25] = mode;
        run(kernel,Q);
    };

    auto sums = [&](int mode)
    {
        nhf_host_par Q = H;
        Q.a[24] = mode;
        Q.n = hdns*hdnblk;
        run(NHK_hdpart,Q);
        Q.n = hdns*32;
        run(NHK_hdsum,Q);
        Q.n = hdns;
        run(NHK_hdfin,Q);
    };

    {
    nhf_host_par Q = H;
    Q.n = int(long(p->knox+1)*(p->knoy+1)*K);
    run(NHK_hdface,Q);
    }

    cellsrun(NHK_hdini,0);
    cellsrun(NHK_hdapl,0);
    cellsrun(NHK_hdr0,0);
    sums(0);

    // the iterations (at most N 46)
    std::vector<double> S(8L*hdns);
    std::string err;
    int done = 0;

    auto any = [&]()
    {
        be->sync(err);
        ++hdsyncs;
        if(bits==64) get<double>(NA_HDS,S.data(),8L*hdns); else get<float>(NA_HDS,S.data(),8L*hdns);
        for(int s=0; s<hdns; ++s)
        if(S[8*s+4]>0.5)
        return true;
        return false;
    };

    // (no wait before the first batch: with all systems stopped at the start it changes nothing)
    bool on = true;

    while(on && done<p->N46)
    {
        const int nb = std::min(std::max(hdbatch,1),p->N46-done);

        for(int it=0; it<nb; ++it)
        {
        cellsrun(NHK_hdapl,1);
        sums(1);
        cellsrun(NHK_hdupd,0);
        sums(2);
        cellsrun(NHK_hdpupd,0);
        }

        done += nb;
        on = any();
    }

    // the iterations of the solve: the most of any system
    int its = 0;
    for(int s=0; s<hdns; ++s)
    its = std::max(its,int(S[8*s+6]+0.5));

    hdbatch = std::max(its,1);
    ++hdcalls;
    hdits += its;

    cellsrun(NHK_hdend,0);
}
