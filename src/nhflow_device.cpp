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
#include"host_threads.h"
#include"nhflow_device_kernels.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"weno_nug_func.h"
#include"nhflow_device_waves.h"
#include"nhflow_filter.h"
#include"gcsl_yskip.h"
#include"solver.h"
#include"nhflow_xwall.h"
#include"nhflow_wall.h"
#include"nhflow_gradient.h"
#include"reefmg_device.h"
#include"nhflow_turbulence.h"
#include<unistd.h>
#include<cstring>
#include<cstdint>
#include"nhflow_pjm_ho.h"
#include"nhflow_membrane_beta.h"
#include"met_forcing.h"
#include"nhflow_breaking_profile.h"
#include"nhflow_curv.h"
#include"nhflow_momentum_SI.h"
#include"momentum_sink.h"
#include<cmath>
#include<cstdlib>
#include<cstring>
#include<sstream>
#include<functional>
#include<chrono>
#include<algorithm>
#include<iostream>
using std::cout;
using std::endl;

// ---------------------------------------------------------------------------------------------------------------------
// the reference device: the kernels in loops on the CPU, in single (N 60 2) or double precision (N 60 3)
// ---------------------------------------------------------------------------------------------------------------------
namespace
{
template<class R>
class nhf_reference : public nhflow_device_backend
{
public:
    ~nhf_reference() override
    {
        free(F);
        free(B);
        free(I);
    }

    std::string name() const override
    {
        return sizeof(R)==8 ? "reference (CPU, double precision)" : "reference (CPU, single precision)";
    }

    int bits() const override {return 8*int(sizeof(R));}

    bool alloc(long nf,long nb,long ni,void *&f,unsigned char *&b,int *&i,std::string &err) override
    {
        // (once more for a new set of grids: nhflow_device_mb::create after a regrid)
        free(F);
        free(B);
        free(I);

        F = (R*)calloc(size_t(nf>0?nf:1),sizeof(R));
        B = (unsigned char*)calloc(size_t(nb>0?nb:1),1);
        I = (int*)calloc(size_t(ni>0?ni:1),sizeof(int));

        if(F==nullptr || B==nullptr || I==nullptr)
        {
        err = "out of memory";
        return false;
        }

        f = F;
        b = B;
        i = I;
        return true;
    }

    void launch(int kernel,const nhf_host_par &H) override
    {
        const long n = nhf_items(kernel,H);
        ++ndisp;

        if(sizeof(R)==8)
        {
        nhk64::nhf_par P;
        nhf_par_from<nhk64::nhf_par,double>(P,H);
        nhk64::nhf_run(kernel,P,(double*)F,B,I,0,n);
        }
        else
        {
        nhk32::nhf_par P;
        nhf_par_from<nhk32::nhf_par,float>(P,H);
        nhk32::nhf_run(kernel,P,(float*)F,B,I,0,n);
        }
    }

    bool sync(std::string &err) override
    {
    if(pre)
    pre();
    return true;
    }

    //  the launches run at once, so they are in order with the reference REEFMG device
    bool share_queue() override {return true;}

    void flush() override
    {
    if(pre)
    pre();
    }

    void launch_batch(int kernel,const nhf_host_par *const *P,int n) override
    {
        for(int m=0; m<n; ++m)
        launch(kernel,*P[m]);
        ndisp -= n-1;
    }

private:
    R *F=nullptr;
    unsigned char *B=nullptr;
    int *I=nullptr;
};
}

// ---------------------------------------------------------------------------------------------------------------------

std::string nhflow_device::unsupported(lexer *p, fdm_nhf *d, ioflow *pflow, bool mb)
{
    std::vector<std::string> w;
    auto no = [&](bool c, const char *what){ if(c) w.push_back(what); };

    no(p->M10>1,"more than one rank (M 10)");
    no(p->A510!=2 && p->A510!=3 && p->A534!=1,"this time scheme (A 510)");

    // the hydrostatic semi-implicit step (A 510 12/13; nhflow_device_si.cpp)
    if(p->A534==1)
    {
    const std::string sw = si_unsupported(p,d,mb);
    if(!sw.empty())
    w.push_back(sw);
    }
    no(p->A534!=1 && p->A520!=0 && p->A520!=2,"the projection A 520 1 (the device has the incremental projection A 520 2)");

    // the projection (A 520 2) as the device has it: nhflow_pjm_corr with nhflow_poisson_pcorr on the Cartesian grid
    if(p->A520==2 && p->A534!=1)
    {
    no(p->A524!=2,"sigma gradients other than A 524 2");
    no(p->A529!=0,"implicit sigma cross terms (A 529 1)");
    no(nhflow_pjm_ho::active(p,d),"the fourth-order operators of the projection (A 508 1)");
    no(d->Pbc!=nullptr,"the predicted pressure of an absorbing edge (B 99 8)");
    no(d->MBETA!=nullptr || d->MBZ!=nullptr,"membranes in the projection");
    no(p->paddle_xm==1 || p->paddle_xp==1,"piston paddles (B 98 9, B 99 9)");

    // the boundary rows read flag7 > 0 and < 0: no node with 0
    int z0=0;
    for(long q=0; q<long(p->imax)*p->jmax*p->kmaxF; ++q)
    if(p->flag7[q]==0)
    ++z0;
    no(z0>0,"nodes with flag7 0");
    }
    no(p->A511!=1,"the HLLC flux (A 511 2)");
    no(p->A514!=4,"a reconstruction other than A 514 4");
    no(p->A527!=0,"WENO-Z or TENO weights (A 527)");
    no(p->A512!=0 && p->A512!=2,"the explicit momentum diffusion (A 512 1)");
    no((p->A512==2 || (p->A512==0 && p->A560>0)) && p->A513!=1 && p->A513!=2,"A 513 other than 1, 2 with the implicit diffusion");
    no(p->A533!=0,"A 533 1");
    no(p->A532<0 || p->A532>2,"A 532 other than 0, 1, 2");
    no(p->A540!=1,"a wetting and drying scheme other than A 540 1");
    // wave breaking: A 550 1, 3 (nhflow_device_brk.cpp)
    {
    const std::string bw = mb || p->A534==1 ? (p->A550>0 ? "wave breaking (A 550)" : "") : brk_unsupported(p);
    if(!bw.empty())
    w.push_back(bw);
    }
    no(p->A560!=0 && p->A560!=1 && p->A560!=21 && p->A560!=2 && p->A560!=22,"the LES model (A 560 31; the device has k-epsilon 1, 21 and k-omega 2, 22)");
    no(p->A560>0 && p->A623>0,"stratified mixing (A 623)");
    no(p->A570>0,"wind (A 570)");
    no(p->A750>0 || p->A770>0,"SEASTATE coupling (A 750, A 770)");
    // (the multi-block grid: the in- and outflow of the blocks G 54 from the host, nhflow_device_mb)
    no(p->B60!=0 && !mb,"discharge boundaries (B 60)");
    // the relaxation zones of the waves (B 90 1): as far as the device has them (nhflow_device_zones)
    if(pflow!=nullptr)
    {
    const std::string zw = pflow->nhflow_device_zones(p,nullptr);
    if(!zw.empty())
    w.push_back(zw);
    }
    // the open edges (B 520 methods 3-6): as far as the device has them (nhflow_device_edges)
    if(pflow!=nullptr)
    {
    const std::string ew = pflow->nhflow_device_edges(p,d,nullptr);
    if(!ew.empty())
    w.push_back(ew);
    }
    no(p->B180>0 || p->B191>0 || p->B192>0,"gravity forcing (B 180, B 191, B 192)");
    no(p->B200>0,"VRANS (B 200)");
    no(p->X10>0,"6DOF bodies (X 10)");
    no(p->X13>0,"floating bodies in the water level (X 13)");
    no(p->X330>0,"membranes (X 330)");
    no(p->X310>0 || p->X320>0,"moorings and nets (X 310, X 320)");
    no(p->A581>0 || p->A583>0 || p->A584>0 || p->A585>0 || p->A586>0 || p->A587>0 || p->A588>0 || p->A589>0 || p->A590>0
       || (p->A580==1 && p->gridgeo!=nullptr) || p->A599==1,"direct forcing solids (A 580-590, A 599)");
    no(p->Z20>0,"rod trees (Z 20)");
    no(p->Z30>0,"FEM structures (Z 30)");
    // CORAL (Z 40) on the host beside the device: its points take the water of the device, its nets act on it (net_forces,
    // points); floating bodies, walls in the water and the stones of DEM are refused with X 10, the thin walls and E 10
    no(p->Z40>0 && (mb || p->geo_curv==1),"CORAL (Z 40) on refined, multi-block or curvilinear grids");
    no(p->Z40>0 && p->A534==1 && momentum_sink::any(),"the nets of CORAL (Z 40) in the semi-implicit step");
    no(p->Z40>0 && (p->X340>0 || p->X193>0),"fish (X 340, X 193) in the nets of CORAL");
    no(p->Z40>0 && d->wall!=nullptr,"walls of CORAL in the water (bag, skirt)");
    no(p->Z50>0,"people in the flood (Z 50)");
    no((p->G1>0 || p->geo_mb>0) && !mb,"mesh refinement and blocks (G 1, G 50 1)");
    // the curvilinear grid (G 50): the explicit hydrostatic step on one block, the semi-implicit step (nhflow_device_si.cpp)
    no(p->geo_curv==1 && p->A520!=0 && p->A534!=1,"the non-hydrostatic pressure on the curvilinear grid in the explicit step (A 520 2; A 520 0 is)");
    no(p->geo_curv==1 && p->A560>0,"the turbulence models on the curvilinear grid");
    // (the semi-implicit step has the diffusion on the curvilinear grid: the compact Laplacian, nhflow_device_si.cpp)
    no(p->geo_curv==1 && p->A512!=0 && p->A534!=1,"the momentum diffusion on the curvilinear grid (A 512) in the explicit step");
    no(p->geo_curv==1 && p->A534!=1 && (p->B98==2 || p->B99==1 || p->B99==2),"relaxation zones on the curvilinear grid in the explicit step (B 98 2, B 99 1, 2)");
    no(p->geo_curv==1 && p->j_dir!=1,"the curvilinear grid with one cell in y");
    no(p->S10>0,"sediment (S 10)");
    no(p->L10>0,"Lagrangian particles (L 10)");
    no(p->E10>0,"DEM (E 10)");
    no(p->Z60>0,"surfers (Z 60)");
    no(p->P160>0,"long-run statistics (P 160)");
    no(p->W150>0,"the landslide (W 150)");
    no(p->W200>0,"atmospheric forcing (W 200)");
    no(p->periodic1>0 || p->periodic3>0,"periodic sides in x or z");
    // periodic in y (C 22): one rank that is its own neighbour (read_grid, periodic_self), the explicit step on one grid
    no(p->periodic2>0 && (mb || p->A534==1 || p->geo_curv==1),"periodic sides in y in the semi-implicit step, on blocks or on the curvilinear grid");
    no(p->P64>0 || p->P65>0 || p->P66>0,"pressure and velocity probes (P 64, P 65, P 66)");
    no(p->P133>0 || p->P134>0,"run-up output (P 133, P 134)");
    no(p->P186>0,"averaged surface output (P 186)");
    no(p->P167>0,"discharge gauges (P 167)");
    no(p->Z40==0 && (d->Fext!=nullptr || d->Gext!=nullptr || d->Hext!=nullptr),"external momentum sources");
    no(p->A380>0,"ice floes (A 380)");
    no(d->zeta!=nullptr || d->hull!=nullptr,"a hull on the water (X 13 2)");
    // met_forcing with the Coriolis force only (W 211 without W 200): on the device
    no(d->wave!=nullptr || (d->met!=nullptr && (d->met->wind || d->met->pressure)) || d->slide!=nullptr || d->thinbody!=nullptr,
       "coupled models of the water column");

    // no solids inside the grid: the solid columns are a later stage (wetting and drying: A 540 1, nhflow_device::wetdry)
    {
    int i,j,k;
    int solid=0;

    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        if(p->flagslice4[IJ]<=0)
        ++solid;

        for(k=0; k<p->knoz; ++k)
        if(p->flag4[IJK]<=0 || p->DF[IJK]!=1)
        ++solid;
    }

    no(solid>0,"solids or direct forcing inside the grid");
    }

    std::string s;
    for(size_t n=0; n<w.size(); ++n)
    s += (n>0 ? ", " : "") + w[n];
    return s;
}

// ---------------------------------------------------------------------------------------------------------------------

// the levels of a REEFMG device hierarchy of the whole grid (reefmg_core::device_setup for one rank) with nzl layers: the
// projection (knoz layers), the eta system of the semi-implicit step (one layer)
static void nhf_rmg_levels(lexer *p, int nzl, std::vector<rmg_level_desc> &rdesc, std::vector<std::vector<double> > &rhx,
                           std::vector<std::vector<double> > &rhy)
{
        const int gx0 = p->knox, gy0 = p->knoy;
        const bool per = p->periodic2>0 && p->j_dir==1;      // periodic sides in y (C 22)
        std::vector<double> gx(gx0+2,1.0), gy(gy0+2,1.0);

        for(int ii=0; ii<gx0+2; ++ii)
        gx[ii] = p->DXN[p->marge-1+ii];
        for(int jj=0; jj<gy0+2; ++jj)
        gy[jj] = p->DYN[p->marge-1+jj];
        gx[0] = gx[1]; gx[gx0+1] = gx[gx0];
        gy[0] = gy[per ? gy0 : 1]; gy[gy0+1] = gy[per ? 1 : gy0];

        double Hx=0.0, Hy=0.0;
        for(int ii=0; ii<gx0; ++ii) Hx += gx[ii+1];
        for(int jj=0; jj<gy0; ++jj) Hy += gy[jj+1];
        Hx /= MAX(gx0,1);
        Hy /= MAX(gy0,1);

        rmg_level_desc d0 = {gx0,gy0,nzl,1,1,1};
        rdesc.push_back(d0);
        rhx.push_back(gx);
        rhy.push_back(gy);

        int ax=gx0, ay=gy0;

        while(true)
        {
            const bool cx = ax>=8 || (ax>=2 && ay>=8);
            const bool cy = ay>=8 || (ay>=2 && ax>=8);
            int rx = cx ? 2 : 1, ry = cy ? 2 : 1;

            if(cx && cy)
            {
            const double r = Hx/Hy;
            if(r> 1.41421356) rx=1;
            if(r< 0.70710678) ry=1;
            }

            if(rx==1 && ry==1)
            break;

            const int bx = (rx==2) ? (ax+1)/2 : ax;
            const int by = (ry==2) ? (ay+1)/2 : ay;
            if(rx==2) Hx *= 2.0;
            if(ry==2) Hy *= 2.0;

            const std::vector<double> &px = rhx.back(), &py = rhy.back();
            std::vector<double> cxw(bx+2,1.0), cyw(by+2,1.0);

            for(int I0=0; I0<bx; ++I0)
            {
                double w=0.0;
                for(int q=0; q<rx; ++q) if(rx*I0+q<ax) w += px[rx*I0+q+1];
                cxw[I0+1] = (w>0.0 ? w : 1.0);
            }

            for(int J0=0; J0<by; ++J0)
            {
                double w=0.0;
                for(int q=0; q<ry; ++q) if(ry*J0+q<ay) w += py[ry*J0+q+1];
                cyw[J0+1] = (w>0.0 ? w : 1.0);
            }

            cxw[0] = cxw[1]; cxw[bx+1] = cxw[bx];
            cyw[0] = cyw[per ? by : 1]; cyw[by+1] = cyw[per ? 1 : by];

            rmg_level_desc dl = {bx,by,nzl,rx,ry,0};
            rdesc.push_back(dl);
            rhx.push_back(cxw);
            rhy.push_back(cyw);
            ax=bx;
            ay=by;
        }

}

// the backend of N 60: 1 Metal, 2 the reference device, 3 the reference device in double precision
nhflow_device_backend* nhflow_device::make_backend(lexer *p, std::string &err)
{
    nhflow_device_backend *b = nullptr;

    if(p->N60==1)
    {
#if REEF3D_NHFLOW_METAL
    b = nhflow_device_metal_create(err,p->knoz);
#else
    err = "the Metal GPU (N 60 1) exists only on macOS; N 60 2 or 3 for the reference device";
#endif
    }

    if(p->N60==2)
    b = new nhf_reference<float>;

    if(p->N60==3)
    b = new nhf_reference<double>;

    if(b==nullptr && err.empty())
    err = "N 60 "+std::to_string(p->N60)+": 1 Metal GPU, 2 reference device, 3 reference device in double";

    return b;
}

nhflow_device::nhflow_device(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pfl, std::string &err, nhflow_turbulence *pturb,
                             nhf_arena *ar)
{
    pflow = pfl;

    // the turbulence model (k-epsilon, k-omega) and its arrays on the host
    tm = (p->A560==1 || p->A560==21) ? 1 : ((p->A560==2 || p->A560==22) ? 2 : 0);

    if(tm>0)
    {
        if(pturb!=nullptr)
        pturb->device_arrays(&tkin,&teps,&tkn,&ten,&twetn,ttq);

        if(tkin==nullptr || teps==nullptr || tkn==nullptr || ten==nullptr || twetn==nullptr || d->EV0==nullptr)
        {
        err = "the arrays of the turbulence model";
        return;
        }

        tqon = (p->A563>0.0 || p->A559>0);

        if(tqon && ttq[0]==nullptr)
        {
        err = "the extra stresses of the turbulence model";
        return;
        }
    }

    // several grids in one memory: the backend of the arena
    if(ar!=nullptr)
    {
    be = ar->be;
    owns_be = false;
    }

    if(ar==nullptr && p->N60==1)
    {
#if REEF3D_NHFLOW_METAL
    be = nhflow_device_metal_create(err,p->knoz);
#else
    err = "the Metal GPU (N 60 1) exists only on macOS; N 60 2 or 3 for the reference device";
#endif
    }

    if(ar==nullptr && p->N60==2)
    be = new nhf_reference<float>;

    if(ar==nullptr && p->N60==3)
    be = new nhf_reference<double>;

    if(be==nullptr)
    {
    if(err.empty())
    err = "N 60 "+std::to_string(p->N60)+": 1 Metal GPU, 2 reference device, 3 reference device in double";
    return;
    }

    bits = be->bits();
    // the signal speeds of the faces: wetdry() forms the momentum fluxes of the faces of a dry column again with them
    keep_speeds = true;
    rk = p->A510==3 ? 3 : 2;

    N = long(p->imax)*long(p->jmax)*long(p->kmax);
    NF = long(p->imax)*long(p->jmax)*long(p->kmaxF);
    NS = long(p->imax)*long(p->jmax);

    // the ghost cell lists from the routines of the CPU
    gn.assign(NG_N,0);
    gl.assign(NG_N,0);
    gc.assign(NG_N,0);
    gtwo.assign(NG_N,0);
    gnt.assign(NG_N,0);

    pd = d;

    // the still water depth of the faces as reconstruct_2D_WL sets them, with their ghost cells (also for the probes)
    {
    int i,j;
    SLICELOOP1
    d->dfx(i,j) = 0.5*(d->depth(i+1,j)+d->depth(i,j));

    SLICELOOP2
    d->dfy(i,j) = 0.5*(d->depth(i,j+1)+d->depth(i,j));

    pgc->gcsl_start1(p,d->dfx,1);
    pgc->gcsl_start2(p,d->dfy,1);
    }

    probe_l.assign(NG_N,std::vector<int>());
    probe_c.assign(NG_N,std::vector<double>());

    long ntot=0;

    nh = (p->A520==2 && p->A534!=1);          // (the semi-implicit step: cnh, nhflow_device_nh.cpp)
    // the implicit momentum diffusion: A 512 2, or A 512 0 with a turbulence model (nhflow_idiff, driver_logic_nhflow)
    dif = (p->A512==2 || (p->A512==0 && tm>0));
    brk = p->A550>0;
    brks = (p->A550==1 && (p->A551==2 || p->A551==3)) || (p->A550==3 && p->A582>0);

    // (the lists of this grid from the pass or the regrid before: nhflow_device_mb)
    const nhf_probes *kp = nullptr;
    if(ar!=nullptr && ar->key>=0 && ar->probes.count(ar->key)>0)
    {
    kp = &ar->probes[ar->key];
    gn = kp->gn;
    gnt = kp->gnt;
    gtwo = kp->gtwo;
    ofl = kp->ofl;
    ofmark = kp->ofmark;
    gwx = kp->gwx;
    gwy = kp->gwy;
    probe_l = kp->l;
    probe_c = kp->c;
    }

    for(int g=0; g<NG_N && kp==nullptr; ++g)
    {
        std::string e;

        if(g==NG_P && !nh)
        continue;

        if((g==NG_KIN || g==NG_EPS || g==NG_EVT) && tm==0)
        continue;

        // the semi-implicit step: no lists of the fluxes (the explicit stages only; the step has its own boundary faces,
        // and start1V / start2V of the curvilinear walls and of the ring of a multi-block grid are no copies)
        if(p->A534==1 && g>=NG_FXE && g<=NG_FZW)
        continue;

        if(!probe(p,pgc,g,e))
        {
        err = e;
        if(owns_be)
        delete be;
        be = nullptr;
        return;
        }
    }

    for(int g=0; g<NG_N; ++g)
    {
    gl[g] = 2*ntot;
    gc[g] = 2*ntot;
    ntot += gn[g];
    }

    // the curvilinear grid: the side walls (nhflow_curv::pair_bc)
    if(kp!=nullptr)
    {
    pairs = kp->pairs;
    pair_lev = kp->pair_lev;
    rivs = kp->rivs;
    }

    else
    {
        std::string e;

        if(!pair_list(p,e))
        {
        err = e;
        if(owns_be)
        delete be;
        be = nullptr;
        return;
        }

        if(ar!=nullptr && ar->key>=0)
        ar->probes[ar->key] = {gn,gnt,gtwo,ofl,pairs,pair_lev,rivs,gwx,gwy,ofmark,probe_l,probe_c};
    }

    // the relaxation zones (nhflow_device_waves.h)
    nhflow_device_waves zw;

    if(pflow!=nullptr && pflow->nhflow_device_zones(p,&zw).empty())
    nz = long(zw.ci.size());

    // the open edges (B 520 methods 3-6) and the background of the zones and the edges (B 510-514, B 523)
    wv = zw;
    if(pflow!=nullptr)
    pflow->nhflow_device_edges(p,d,&wv);
    ne = long(wv.ei.size());

    // the open sides of a coast
    if(pflow!=nullptr)
    pflow->nhflow_device_lateral(p,lci,lcj,lz);

    zbg = false;
    for(long z=0; z<nz; ++z)
    if(zw.flag[z]&24)
    zbg = true;

    irrwe.clear();
    if(nz>0 && zw.irr)
    for(int m=0; m<zw.M; ++m)
    {
    irrwe.push_back(zw.comp[9*m+7]);
    irrwe.push_back(zw.comp[9*m+8]);
    }

    // the sizes of the arrays
    const int mg = 5;
    long len[NA_N];

    for(int a=0; a<NA_N; ++a)
    len[a] = N;

    len[NA_OMF] = NF;

    for(int a=NA_E0; a<=NA_DW; ++a)
    len[a] = NS;

    len[NA_CX] = 36L*(p->knox+2*mg+4);
    len[NA_CY] = 36L*(p->knoy+2*mg+4);
    len[NA_DXN] = len[NA_DXP] = p->knox+1+4*mg;
    len[NA_DYN] = len[NA_DYP] = p->knoy+1+4*mg;
    len[NA_DZN] = len[NA_DZP] = p->knoz+1+4*mg;
    len[NA_WVC] = 32;
    len[NA_ZRG] = len[NA_ZRB] = len[NA_ZPH] = len[NA_ZET] = nz;
    len[NA_TU] = len[NA_TV] = len[NA_TW] = nz*p->knoz;
    len[NA_ICP] = 9L*zw.M;
    len[NA_ICS] = len[NA_ISS] = nz*zw.M;
    len[NA_ITM] = 2L*zw.M;
    len[NA_BED] = NS;
    len[NA_KS] = NS;
    len[NA_VISC] = len[NA_EV] = len[NA_FU] = len[NA_FV] = len[NA_FW] = len[NA_XU] = len[NA_XV] = len[NA_XW] = dif ? N : 0;
    len[NA_ZP] = p->knoz+1+4*mg;
    {
    // the sigma metrics: the projection and the implicit diffusion
    const bool sg = nh || dif;
    const long nf = sg ? NF : 0, ns = sg ? NS : 0;
    len[NA_SIG] = len[NA_SGX] = len[NA_SGY] = len[NA_SGXX] = nf;
    len[NA_SGZ] = len[NA_BX] = len[NA_BY] = len[NA_BXX] = len[NA_BYY] = len[NA_EF] = len[NA_EFB] = ns;
    len[NA_FK] = sg ? 64 : 0;
    len[NA_P] = len[NA_PC] = len[NA_RHS] = nf;
    for(int a=NA_MP; a<=NA_MB; ++a)
    len[a] = nf;
    }
    // the turbulence model
    {
    const long nt = tm>0 ? N : 0;
    len[NA_KIN] = len[NA_EPS] = len[NA_KN] = len[NA_EN] = len[NA_EV0] = nt;
    len[NA_EVH] = (tm>0 && p->A561>0) ? N : 0;
    len[NA_PK] = len[NA_PK0] = nt;
    len[NA_PKB] = (tm>0 && p->A566==1) ? N : 0;
    len[NA_TQ] = tqon ? 6*N : 0;
    len[NA_WDH] = (tm>0 && p->A564==2 && p->A559==0) ? N : 0;
    len[NA_WDS] = (tm>0 && p->A567==5) ? N : 0;
    len[NA_SOL] = len[NA_TWD] = len[NA_TWK] = len[NA_TWU] = len[NA_TX] = len[NA_TX0] = nt;
    len[NA_TRX] = (tm>0 && nz>0) ? N : 0;
    len[NA_TC] = tm>0 ? 64 : 0;
    len[NA_ZN] = tm>0 ? p->knoz+1+4*mg : 0;
    len[NA_WLN] = tm>0 ? NS : 0;
    }
    len[NA_WLI] = dif ? NS : 0;
    len[NA_ZBE] = 2*nz;
    len[NA_ZBU] = 4*nz*p->knoz;
    len[NA_EBG] = 3*ne;
    len[NA_EBF] = ne*p->knoz;
    len[NA_EDQ] = ne>0 ? 8 : 0;
    len[NA_EDH] = 2*ne;
    len[NA_ECG] = (ne>0 && p->geo_curv==1) ? 3*ne : 0;
    curv = p->geo_curv==1;
    len[NA_CG] = curv ? NHF_CG*NS : 0;
    fcon = pd->met!=nullptr && pd->met->coriolis;
    len[NA_FC] = fcon ? NS : 0;
    // the forces of CORAL's nets
    xnets = p->Z40>0 && momentum_sink::any();
    for(int a=NA_XU0; a<=NA_XW1; ++a)
    len[a] = xnets ? N : 0;
    // the semi-implicit step (A 510 12/13: A 534 1)
    {
    const bool sion = p->A534==1;
    for(int a=NA_SU0; a<=NA_SVD; ++a)
    len[a] = sion ? N : 0;
    len[NA_SU0] = len[NA_SV0] = len[NA_SW0] = 0;      // (the state read in place)
    for(int a=NA_SE0; a<=NA_SETB; ++a)
    len[a] = sion ? NS : 0;
    len[NA_SGE] = sion ? NHF_SG*NS : 0;
    // the second-order time levels (nhflow_momentum_SI: tl2)
    sblk = ar!=nullptr;
    stl = sion && !nhflow_momentum_SI::blockform();
    for(int a : {NA_TLAU,NA_TLAV,NA_TLAW,NA_TLFX,NA_TLFY})
    len[a] = stl ? N : 0;
    len[NA_TLOM] = stl ? NF : 0;
    for(int a : {NA_TLMX,NA_TLMY,NA_TLHX,NA_TLHY,NA_TLHC,NA_TLHE,NA_TLDT})
    len[a] = stl ? NS : 0;
    len[NA_TLWD] = stl ? 4*NS : 0;
    // the relaxation zones of the step
    // (A 505 1 on a Cartesian grid only)
    szon = (sion && nz>0) ? (p->A505==1 && p->geo_curv!=1 ? 2 : 1) : 0;
    szf = -1.0;
    szg = zw.rg;
    szb = zw.rb;
    len[NA_RZS] = szon>0 ? 4*NS : 0;
    len[NA_RZU] = len[NA_RZV] = szon>0 ? N : 0;
    len[NA_RZD] = szon>0 ? NS : 0;
    len[NA_RZG] = len[NA_RZB] = szon>0 ? nz : 0;
    // the coupled system of eta and the non-hydrostatic pressure (A 520 > 0)
    // (blockform, tp2, without the acceleration of the step before in the slopes: TLAU, TLAV stay 0)
    cnh = sion && p->A520>0;
    tlh = stl || cnh;
    if(cnh && !stl)
    {
    len[NA_TLAU] = len[NA_TLAV] = N;
    len[NA_TLWD] = 4*NS;
    len[NA_TLOM] = NF;
        for(int a : {NA_TLMX,NA_TLMY,NA_TLHX,NA_TLHY})
        len[a] = NS;
    }
    for(int a : {NA_CWH,NA_CWO,NA_CAC,NA_CPW,NA_CDE,NA_CEP})
    len[a] = cnh ? NS : 0;
    for(int a : {NA_CWS,NA_CPH,NA_CPO,NA_CPG,NA_CNX,NA_CNY})
    len[a] = cnh ? N : 0;
    for(int a : {NA_CCX,NA_CCY})                       // the explicit part of a grid that is not orthogonal
    len[a] = (cnh && p->geo_curv==1) ? N : 0;
    len[NA_CZN] = cnh ? p->knoz+1 : 0;
    len[NA_CMG] = cnh ? nh_levels(p,ar,p->knoz+1,0) : 0;
    if(sion && ar!=nullptr && ar->ceta)                // refined grids: the eta system alone
    {
    nh_swap();
    epw = nh_levels(p,ar,1,len[NA_CMG]);
    len[NA_CMG] = epw + ((long(cl[0].nx)*cl[0].ny+63)/64)*64;
    nh_swap();
    }
    len[NA_SRED] = sion ? 8L*p->knox*NHF_RED : 0;
    if(sion)
    len[NA_VISC] = len[NA_EV] = N;

    sbw = 0;
    if(sion)
    for(int n=0; n<p->gcbsl4_count; ++n)
    if(p->gcbsl4[n][3]>0 && !(p->j_dir==0 && (p->gcbsl4[n][3]==2 || p->gcbsl4[n][3]==3)))
    ++sbw;
    len[NA_SBF] = len[NA_SBN] = 5*sbw;
    len[NA_SBQ] = 5L*p->knoz*sbw;

    // the eta system on the GPU alone (si_gsolve): as the REEFMG device of the eta system below (one grid)
    sgalloc = sion && bits==32 && ar==nullptr && getenv("REEF3D_NHFLOW_DEVICE_HOSTSOLVE")==nullptr;
    len[NA_SGF] = sgalloc ? 4*NS : 0;
    len[NA_SGW] = sgalloc ? 2*NS + 2*(NS/256+2) + 8 : 0;   // the pattern, the one before, the partial counts, the counts

    // A 512 2 on one grid: the implicit horizontal diffusion along the layers (nhflow_momentum_SI::hdiff_implicit)
    hdon = sion && ar==nullptr && p->A512==2 && p->geo_mb==0 && p->G1==0 && !(p->A550==1 || p->A550>=3);
    hdnc = p->j_dir==1 ? 3 : 2;
    hdns = hdnc*p->knoz;
    hdnblk = (p->knox*p->knoy + 255)/256;
    len[NA_HDX] = len[NA_HDR] = len[NA_HDP] = len[NA_HDA] = hdon ? 3*N : 0;
    len[NA_HDF] = hdon ? 2*N : 0;
    len[NA_HDD] = hdon ? N : 0;
    len[NA_HDS] = hdon ? 8L*hdns + 8 : 0;
    len[NA_HDPS] = hdon ? 3L*hdns*hdnblk + 3L*32*hdns : 0;

    // the tracers and the density
    const bool tron = sion && p->A600>0;
    const bool two = tron && p->A600>=2;
    const bool den = tron && p->A620>0;
    for(int a=NA_TRC0; a<=NA_TRGV; ++a)
    len[a] = 0;
    if(tron)
    {
    for(int a : {NA_TRC0,NA_TRCO0,NA_TRCX0,NA_TRFX0,NA_TRFY0,NA_TRTX,NA_TRTY,NA_TRTH,NA_TRTC0})
    len[a] = N;
    for(int a : {NA_TRC1,NA_TRCO1,NA_TRCX1,NA_TRFX1,NA_TRFY1,NA_TRTC1})
    len[a] = two ? N : 0;
    for(int a : {NA_TRWN0,NA_TRWN1,NA_TRWL0,NA_TRWL1,NA_TRMN0,NA_TRMN1,NA_TRMX0,NA_TRMX1,NA_TRZB,NA_TRVIO})
    len[a] = NS;
    len[NA_TROM] = (p->knoz+1)*NS;
    len[NA_TRBV] = 2L*p->knoz*sbw;
    len[NA_TRKV] = len[NA_TRN2] = (p->A623>0 && p->A560==0 && (p->A547_c>0.0 || p->A547_nu0>0.0)) ? N : 0;
    len[NA_TRRED] = long(p->knox)*NHF_RED;
    for(int a : {NA_TRRO,NA_TRBFX,NA_TRBFY,NA_TRBX,NA_TRBY,NA_TRSV0})
    len[a] = den ? N : 0;
    len[NA_TRSV1] = (den && two) ? N : 0;
    len[NA_TRBIN] = len[NA_TRCLP] = 2*NS;
    len[NA_TRST] = 12L*p->knox*NHF_RED;
    len[NA_TRGV] = 6L*std::max(p->P51,0);
    }
    }
    len[NA_VB] = brk ? NS : 0;
    len[NA_VBW] = len[NA_AGE] = len[NA_AGEN] = p->A550==3 ? NS : 0;
    len[NA_ETF] = len[NA_ETFW] = (p->A550==3 && p->A542>0.0) ? NS : 0;
    len[NA_EX] = len[NA_EY] = brks ? NS : 0;
    len[NA_BRR] = brk ? 4L*p->knox : 0;
    len[NA_RED] = 8L*p->knox*NHF_RED;
    len[NA_GC] = 2*ntot;
    len[NA_GT] = gtmax;

    if(!keep_speeds)
    len[NA_SXL] = len[NA_SXR] = len[NA_SYL] = len[NA_SYR] = 0;

    if(rk==2)
    len[NA_UH2] = len[NA_VH2] = len[NA_WH2] = len[NA_E2] = 0;

    // 16 byte alignment
    offF[0]=0;
    for(int a=0; a<NA_N; ++a)
    offF[a+1] = offF[a] + ((len[a]+3)/4)*4;

    long lb[NB_N];
    for(int a=0; a<NB_N; ++a)
    lb[a] = N;
    lb[NB_F7] = NF;
    for(int a=NB_WET; a<=NB_DRY; ++a)
    lb[a] = NS;
    lb[NB_ZFL] = nz;
    lb[NB_WALL] = (p->A519==2 || tm>0) ? N : 0;
    lb[NB_WALLF] = lb[NB_TSOL] = tm>0 ? N : 0;
    lb[NB_WETN] = tm>0 ? NS : 0;
    lb[NB_TFLAG] = tm>0 ? 16 : 0;
    lb[NB_BRF] = lb[NB_BRD] = lb[NB_BRZ] = brk ? NS : 0;
    lb[NB_IO] = nh ? N : 0;
    lb[NB_SXOK] = (nh || dif) ? NF : 0;
    lb[NB_RMG] = 0;
    lb[NB_HOM] = (ar!=nullptr && stl) ? NS : 0;
    lb[NB_TRMK] = lb[NB_TROWN] = (ar!=nullptr && p->A534==1 && p->A600>0) ? NS : 0;

    // the solve of the projection on the device (N 60 1/2; N 60 3 and REEF3D_NHFLOW_DEVICE_HOSTSOLVE: the solver of
    // the CPU on the host): the hierarchy of reefmg_core::device_setup for one rank, level 0 in B
    std::vector<rmg_level_desc> rdesc;
    std::vector<std::vector<double> > rhx, rhy;
    const long page = sysconf(_SC_PAGESIZE)>0 ? sysconf(_SC_PAGESIZE) : 16384;

    if((nh || dif) && bits==32 && getenv("REEF3D_NHFLOW_DEVICE_HOSTSOLVE")==nullptr)
    {
        const int gx0 = p->knox, gy0 = p->knoy, nzl = p->knoz;
        nhf_rmg_levels(p,nzl,rdesc,rhx,rhy);

        const rmg_layout lay(gx0,gy0,nzl,true,true);
        lb[NB_RMG] = lay.bytes + 2*page;
        rmgsk = lay.sk;
        rmgsi = lay.si;
        rmghh = lay.hh;
        for(int m=0; m<RMG_NARRAY && m<64; ++m)
        rmgaoff[m] = lay.off[m];

        // nhk_pmat writes the rows straight into level 0 where the seven coefficient arrays are evenly spaced (not in
        // the check mode, which compares M; REEF3D_NHFLOW_DEVICE_NOFUSE=1: nhk_rmgrows copies them from M)
        rmgfuse = !chk_rows && getenv("REEF3D_NHFLOW_DEVICE_NOFUSE")==nullptr;
        dfuse = true;
        for(int m=1; m<7; ++m)
        if(rmgaoff[RMG_P+m]-rmgaoff[RMG_P] != m*(rmgaoff[RMG_N]-rmgaoff[RMG_P]) || (rmgaoff[RMG_N]-rmgaoff[RMG_P])%4!=0)
        rmgfuse = dfuse = false;

        const char *es = getenv("REEF3D_NHFLOW_DEVICE_DSWEEPS");
        if(es!=nullptr && atoi(es)>0)
        dsweeps = atoi(es);

        const char *eu = getenv("REEF3D_NHFLOW_DEVICE_TTOL");
        if(eu!=nullptr && atof(eu)>0.0)
        ttol = atof(eu);

        const char *et = getenv("REEF3D_NHFLOW_DEVICE_PTOL");
        if(et!=nullptr && atof(et)>0.0)
        ptol = atof(et);
    }

    // the eta system of the semi-implicit step on the device (N 60 1/2): a second hierarchy with one layer, level 0 in B
    std::vector<rmg_level_desc> sdesc;
    std::vector<std::vector<double> > shx, shy;
    lb[NB_SRMG] = 0;

    // (a grid of the multi-block grid: only for the V-cycles of the preconditioner of the eta system of all grids on the
    // device, REEF3D_NHFLOW_DEVICE_MB_VCYCLES=1, nhflow_device_mb)
    if(p->A534==1 && bits==32 && getenv("REEF3D_NHFLOW_DEVICE_HOSTSOLVE")==nullptr
       && (ar==nullptr || getenv("REEF3D_NHFLOW_DEVICE_MB_VCYCLES")!=nullptr))
    {
        nhf_rmg_levels(p,1,sdesc,shx,shy);
        const rmg_layout lay(p->knox,p->knoy,1,true,true);
        lb[NB_SRMG] = lay.bytes + 2*page;
        srmgsk = lay.sk;
        srmgsi = lay.si;
        srmghh = lay.hh;
        for(int m=0; m<RMG_NARRAY && m<64; ++m)
        srmgaoff[m] = lay.off[m];
    }

    offB[0]=0;
    for(int a=0; a<NB_N; ++a)
    offB[a+1] = offB[a] + ((lb[a]+15)/16)*16;

    long li[NI_N];
    li[NI_TOPK] = li[NI_BEDK] = NS;
    li[NI_GL] = 2*ntot;
    li[NI_GW] = long(gwx.size() + gwy.size());
    li[NI_ZCI] = li[NI_ZCJ] = nz;
    li[NI_ZIX] = NS;
    li[NI_EDG] = 3*ne;
    li[NI_EDM] = ne>0 ? 16 : 0;
    li[NI_OFL] = long(ofl.size());
    li[NI_PAIR] = long(pairs.size() + rivs.size());
    li[NI_SBW] = 10*sbw;
    li[NI_SBC] = 6*sbw;
    li[NI_CNB] = cnh ? 4*NS : 0;
    li[NI_TRF] = (p->A534==1 && p->A600>0) ? 2*NS : 0;
    li[NI_TRG] = (p->A534==1 && p->A600>0) ? std::max(p->P51,0) : 0;
    li[NI_SGE] = sgalloc ? 9*NS + 8 : 0;                     // the cells, the table, the neighbours, the reach
    li[NI_TRC] = (p->A534==1 && p->A600>0) ? 5*sbw : 0;

    offI[0]=0;
    for(int a=0; a<NI_N; ++a)
    offI[a+1] = offI[a] + ((li[a]+3)/4)*4;

    // an arena: pass 1 records the sizes, pass 2 gives this grid its part (the offsets of the whole memory)
    if(ar!=nullptr)
    {
        if(ar->sizing)
        {
        ar->nF += offF[NA_N] + 4;
        ar->nB += offB[NB_N] + 16;
        ar->nI += offI[NI_N] + 4;
        err = "the sizes of the arena";
        be = nullptr;
        return;
        }

        const long bF = ((ar->nF+3)/4)*4, bB = ((ar->nB+15)/16)*16, bI = ((ar->nI+3)/4)*4;

        for(int a=0; a<=NA_N; ++a)
        offF[a] += bF;
        for(int a=0; a<=NB_N; ++a)
        offB[a] += bB;
        for(int a=0; a<=NI_N; ++a)
        offI[a] += bI;

        ar->nF = offF[NA_N];
        ar->nB = offB[NB_N];
        ar->nI = offI[NI_N];
        F = ar->F;
        B = ar->B;
        I = ar->I;
    }

    else
    if(!be->alloc(offF[NA_N],offB[NB_N],offI[NI_N],F,B,I,err))
    {
    delete be;
    be = nullptr;
    return;
    }

    bytes = (offF[NA_N]-offF[0])*(bits/8) + (offB[NB_N]-offB[0]) + 4*(offI[NI_N]-offI[0]);

    // the REEFMG device of the solve, its level 0 in B (page aligned)
    if(lb[NB_RMG]>0)
    {
        const uintptr_t at = (uintptr_t)(B + offB[NB_RMG]);
        rmgoff = offB[NB_RMG] + long((page - long(at%uintptr_t(page)))%page);
        std::memset(B+rmgoff,0,size_t(lb[NB_RMG]-2*page));

        std::string e;
        rmg = reefmg_device_create(p->N60==1 ? 1 : 2,e);

        if(rmg!=nullptr)
        rmg->use_buffer(be->bytes_buffer(),rmgoff);

        if(rmg!=nullptr && !rmg->build(rdesc,0,p->periodic2>0 && p->j_dir==1 ? 1 : 0,true,B+rmgoff,e))
        {
        delete rmg;
        rmg = nullptr;
        }

        if(rmg==nullptr)
        {
        rmgmsg = "the solve on the host (the REEFMG device: "+e+")";
        dfuse = false;
        }

        else
        {
        // the tail of the V-cycle from smaller levels on than REEFMG's default (2048 columns): 150 was the fastest on
        // the tank of stage 0 (validation/05_profile_device); REEFMG_DEVICE_TAIL wins
        if(getenv("REEFMG_DEVICE_TAIL")==nullptr)
        rmg->set_tail_columns(150);

        rmglev = int(rdesc.size());
        for(int l=0; l<rmglev; ++l)
        {
        float *hx = (float*)rmg->arr(l,RMG_HX), *hy = (float*)rmg->arr(l,RMG_HY);
        for(int ii=0; ii<rdesc[l].nx+2; ++ii) hx[ii] = float(rhx[l][ii]);
        for(int jj=0; jj<rdesc[l].ny+2; ++jj) hy[jj] = float(rhy[l][jj]);
        }

        }
    }

    // the REEFMG device of the eta system of the semi-implicit step, its level 0 in B (page aligned)
    if(lb[NB_SRMG]>0)
    {
        const uintptr_t at = (uintptr_t)(B + offB[NB_SRMG]);
        srmgoff = offB[NB_SRMG] + long((page - long(at%uintptr_t(page)))%page);
        std::memset(B+srmgoff,0,size_t(lb[NB_SRMG]-2*page));

        std::string e;
        srmg = reefmg_device_create(p->N60==1 ? 1 : 2,e);

        if(srmg!=nullptr)
        srmg->use_buffer(be->bytes_buffer(),srmgoff);

        if(srmg!=nullptr && !srmg->build(sdesc,0,0,true,B+srmgoff,e))
        {
        delete srmg;
        srmg = nullptr;
        }

        if(srmg==nullptr)
        srmgmsg = "the eta system on the host (the REEFMG device: "+e+")";

        else
        {
        // as the eta system of the blocks (nhflow_device_mb, validation 32): the levels of at most 2048 columns of one colour
        // in one launch, 1/1 sweeps
        if(getenv("REEFMG_DEVICE_TAIL")==nullptr)
        srmg->set_tail_columns(2048);

        if(const char *es = getenv("REEF3D_NHFLOW_DEVICE_KSWEEPS"))
        {
        int a1=1, b1=1;
        if(sscanf(es,"%d,%d",&a1,&b1)==2 && a1>=0 && b1>=0 && a1+b1>0)
        {
        spre = a1;
        spost = b1;
        }
        }

        if(const char *es = getenv("REEF3D_NHFLOW_DEVICE_SFLOOR"))
        sgfloor = atoi(es)!=0;

        srmglev = int(sdesc.size());
        for(int l=0; l<srmglev; ++l)
        {
        float *hx = (float*)srmg->arr(l,RMG_HX), *hy = (float*)srmg->arr(l,RMG_HY);
        for(int ii=0; ii<sdesc[l].nx+2; ++ii) hx[ii] = float(shx[l][ii]);
        for(int jj=0; jj<sdesc[l].ny+2; ++jj) hy[jj] = float(shy[l][jj]);
        }

        // the rows of the cells outside the domain: identity, inactive
        float *P0 = (float*)srmg->arr(0,RMG_P);
        unsigned char *A0 = (unsigned char*)srmg->arr(0,RMG_ACT);
        for(int ii=0; ii<p->knox; ++ii)
        for(int jj=0; jj<p->knoy; ++jj)
        {
        const long r = (ii+1)*srmgsi + ((ii+jj)&1)*srmghh + ((jj+1)>>1);
        P0[r] = 1.0f;
        A0[r] = 0;
        }
        }
    }

    // one queue for the step and the solves, where every REEFMG device of this grid binds the buffer of B itself
    if(one_queue() && (rmg!=nullptr || srmg!=nullptr) && (rmg==nullptr || rmg->one_buffer()) && (srmg==nullptr || srmg->one_buffer()))
    qshare = be->share_queue();

    // the lists
    for(int g=0; g<NG_N; ++g)
    {
        const std::vector<int> &L = probe_l[g];
        const std::vector<double> &C = probe_c[g];

        for(long e=0; e<gn[g]; ++e)
        {
        I[offI[NI_GL] + gl[g] + 2*e]   = L[2*e];
        I[offI[NI_GL] + gl[g] + 2*e+1] = L[2*e+1];
        }

        if(bits==64)
        for(long e=0; e<2*gn[g]; ++e)
        ((double*)F)[offF[NA_GC] + gc[g] + e] = C[e];
        else
        for(long e=0; e<2*gn[g]; ++e)
        ((float*)F)[offF[NA_GC] + gc[g] + e] = float(C[e]);
    }

    probe_l.clear();
    probe_c.clear();

    for(size_t e=0; e<gwx.size(); ++e)
    I[offI[NI_GW]+e] = gwx[e];
    for(size_t e=0; e<gwy.size(); ++e)
    I[offI[NI_GW]+gwx.size()+e] = gwy[e];

    // the grid part of the parameters
    H0 = new nhf_host_par;
    nhf_host_par &H = *H0;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin; H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax; H.kmaxF=p->kmaxF;
    H.sjk = p->jmax*p->kmax;
    H.sjf = p->jmax*p->kmaxF;
    H.mg = mg;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.ulast=p->ulast; H.vlast=p->vlast; H.wlast=p->wlast;
    H.jdir = p->j_dir ? 1 : 0;
    H.ydir = p->y_dir;
    H.g = fabs(p->W22);
    H.g981 = 9.81;
    H.a544 = p->A544;
    H.a531 = p->A531;
    H.a532 = p->A532;
    H.psi = 1.0e-6;
    H.eps = 0.0;
    H.wdc = p->A544 + 1.0e-6;
    H.wdeep = p->A545*p->A544;
    H.dw = p->A541>0.0 ? 1 : 0;
    // the bed friction after the update, unless the implicit diffusion carries it (nhflow_bcmom::bed_implicit)
    H.fric = (p->A519>=1 && p->A518!=2 && !dif ? 1 : 0) | (p->A519==2 ? 2 : 0);
    H.dif = dif ? (1 | (p->A518==2 ? 2 : 0) | (p->A519>=1 && p->A518!=2 ? 4 : 0) | (p->A513==2 ? 8 : 0)
                   | ((p->A561>0 && tm>0) || p->A556<1.0 ? 16 : 0)) : 0;
    H.b57 = p->B57;
    H.a541 = p->A541;
    H.cv = curv ? int(offF[NA_CG]) : -1;

    // the static fields
    int i,j,k,n;
    const int marge = mg;

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
        const long q = IJ;
        B[offB[NB_WET]+q]  = p->wet[q]!=0 ? 1 : 0;
        B[offB[NB_DEEP]+q] = p->deep[q]!=0 ? 1 : 0;
        B[offB[NB_FS1]+q]  = p->flagslice1[q]>0 ? 1 : 0;
        B[offB[NB_FS2]+q]  = p->flagslice2[q]>0 ? 1 : 0;
        B[offB[NB_FS4]+q]  = p->flagslice4[q]>0 ? 1 : 0;
        B[offB[NB_FSN]+q]  = p->flagslice4[q]<0 ? 1 : 0;
        I[offI[NI_TOPK]+q] = -10000;
        I[offI[NI_BEDK]+q] = -10000;
    }

    for(long q=0; q<N; ++q)
    {
        B[offB[NB_F1]+q] = p->flag1[q]>0 ? 1 : 0;
        B[offB[NB_F2]+q] = p->flag2[q]>0 ? 1 : 0;
        B[offB[NB_F3]+q] = p->flag3[q]>0 ? 1 : 0;
        B[offB[NB_F4]+q] = p->flag4[q]>0 ? 1 : 0;
        B[offB[NB_DF]+q] = p->DF[q]==1 ? 1 : (p->DF[q]<0 ? 2 : 0);
    }

    for(long q=0; q<NF; ++q)
    B[offB[NB_F7]+q] = p->flag7[q]>0 ? 1 : 0;

    // the cells whose vertical slope reconstruct_3D_z (A 514 4) sets to 0: start3V(DFDX,1) zeroes the slopes next to
    // the boundaries of the W grid (the top cells of the columns); found by the routine itself on a field of ones
    {
    std::vector<double> t(N,1.0);
    pgc->start3V(p,t.data(),1);

    LOOP
    B[offB[NB_DZ0]+IJK] = t[IJK]==0.0 ? 1 : 0;
    }

    // the projection (A 520 2): IO of the cells, the nodes where sigma_update forms sigxx
    if(nh)
    for(long q=0; q<N; ++q)
    B[offB[NB_IO]+q] = (unsigned char)(p->IO[q]>=0 && p->IO[q]<=2 ? p->IO[q] : 3);

    if(nh || dif)
    {
    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    for(k=0; k<p->knoz+1; ++k)
    B[offB[NB_SXOK]+FIJK] = (d->SOLID[IJK]>0 && d->SOLID[IJKm1]>0) ? 1 : 0;
    }

    // wave breaking: the relaxation zones
    if(brk)
    brk_ini(p);

    // the top and bed entries of the columns in the boundary list (nhflow_sigma::omega_update)
    for(n=0; n<p->gcb4_count; ++n)
    if(p->gcb4[n][3]>0)
    {
        i = p->gcb4[n][0];
        j = p->gcb4[n][1];
        k = p->gcb4[n][2];

        if(p->gcb4[n][3]==6 && p->gcb4[n][4]==3)
        I[offI[NI_TOPK]+IJ] = k;

        if(p->gcb4[n][3]==5 && p->gcb4[n][4]==21)
        I[offI[NI_BEDK]+IJ] = k;
    }

    std::vector<double> v;

    v.assign(d->depth.V,d->depth.V+NS);
    if(bits==64) put<double>(NA_DEP,v.data(),NS); else put<float>(NA_DEP,v.data(),NS);
    v.assign(d->dfx.V,d->dfx.V+NS);
    if(bits==64) put<double>(NA_DFX,v.data(),NS); else put<float>(NA_DFX,v.data(),NS);
    v.assign(d->dfy.V,d->dfy.V+NS);
    if(bits==64) put<double>(NA_DFY,v.data(),NS); else put<float>(NA_DFY,v.data(),NS);
    if(bits==64) put<double>(NA_DFYD,v.data(),NS); else put<float>(NA_DFYD,v.data(),NS);
    v.assign(d->dfx.V,d->dfx.V+NS);
    if(bits==64) put<double>(NA_DFXD,v.data(),NS); else put<float>(NA_DFXD,v.data(),NS);

    auto put1 = [&](int a, double *x, long nx)
    {
        if(bits==64) put<double>(a,x,nx); else put<float>(a,x,nx);
    };
    put1(NA_DXN,p->DXN,p->knox+1+4*mg);
    put1(NA_DXP,p->DXP,p->knox+1+4*mg);
    put1(NA_DYN,p->DYN,p->knoy+1+4*mg);
    put1(NA_DYP,p->DYP,p->knoy+1+4*mg);
    put1(NA_DZN,p->DZN,p->knoz+1+4*mg);
    put1(NA_DZP,p->DZP,p->knoz+1+4*mg);

    // the projection and the implicit diffusion: sig of the nodes, the slopes and curvatures of the depth of
    // sigma_update (the bed does not move), the coefficients of its filter
    if(nh || dif)
    {
    put1(NA_SIG,p->sig,NF);
    // the slopes of the depth in every column: those of d (sigma_update) are 0 in the dry columns of the moment,
    // a column that wets later needs its own (nhflow_gradient::sx, sy of the depth, A 524 2)
    {
    std::vector<double> bx(d->Bx.V,d->Bx.V+NS), by(d->By.V,d->By.V+NS);
    nhflow_gradient gr(p);

    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
    gr.i = i;
    gr.j = j;
    bx[IJ] = gr.sx(d->depth);
    if(p->j_dir==1)
    by[IJ] = gr.sy(d->depth);
    }

    put1(NA_BX,bx.data(),NS);
    put1(NA_BY,by.data(),NS);
    }
    put1(NA_BXX,d->Bxx.V,NS);
    put1(NA_BYY,d->Byy.V,NS);

    nhflow_filter flt(p);
    sgh = flt.half_width();
    std::vector<double> c = flt.coefficients();
    c.resize(64,0.0);
    put1(NA_FK,c.data(),64);

    hpc.assign(size_t(p->imax)*p->jmax*(p->kmax+2),0.0);
    }

    // the viscosities of the implicit diffusion (VISC: W 2 of driver_ini_nhflow; EV: 0 without a turbulence model)
    if(dif)
    {
    put1(NA_VISC,d->VISC,N);
    std::vector<double> z(N,0.0);
    put1(NA_EV,d->EV!=nullptr ? d->EV : z.data(),N);
    }

    // the bed (the zone targets, the cliffs of A 541)
    {
    std::vector<double> v(d->bed.V,d->bed.V+NS);
    put1(NA_BED,v.data(),NS);
    v.assign(d->ks.V,d->ks.V+NS);
    put1(NA_KS,v.data(),NS);
    }

    // the wall faces of the cells for the friction of A 519 2 and the wall functions (nhflow_wall.h): bits 0-5 x-, x+,
    // y-, y+, bed, top
    if(p->A519==2 || tm>0)
    LOOP
    {
    int w[6];
    nhflow_wall_faces(p,i,j,k,w);
    B[offB[NB_WALL]+IJK] = (unsigned char)(w[0] | (w[1]<<1) | (w[2]<<2) | (w[3]<<3) | (w[4]<<4) | (w[5]<<5));
    }

    // the turbulence model: the constants (nhf_tci, as the CPU forms them), the faces of the cells at solids
    // (nhflow_turb_solid without the dry land of A 541, which nhk_tpk adds), SOLID, ZN, the side wall distances (walldist_h,
    // walldist_s: the walls of the initial state, as the CPU computes them at its first call), the factors of the
    // relaxation zones (turb_relax_nhflow on a field of ones)
    if(tm>0)
    {
        using namespace nhk64;
        const bool ke = tm==1;
        std::vector<double> c(64,0.0);
        c[TC_MODEL] = tm;
        c[TC_URANS] = (p->A560==21 || p->A560==22) ? 1 : 0;
        c[TC_A564] = p->A564;
        c[TC_A565] = p->A565;
        c[TC_A566] = p->A566;
        c[TC_A567] = p->A567;
        c[TC_A559] = p->A559;
        c[TC_A561] = p->A561;
        c[TC_T33] = p->T33;
        c[TC_B11] = p->B11;
        c[TC_A519] = p->A519;
        c[TC_A518] = p->A518;
        c[TC_QCR] = p->A563>0.0 ? 1 : 0;
        c[TC_A563] = p->A563;
        c[TC_CMU] = p->cmu;
        c[TC_KAPPA] = 0.4;
        c[TC_SIGK] = ke ? 1.0 : 2.0;
        c[TC_SIGE] = ke ? 1.3 : 2.0;
        c[TC_C1] = ke ? 1.44 : 5.0/9.0;
        c[TC_C2] = ke ? 1.92 : 3.0/40.0;
        c[TC_T31] = p->T31;
        c[TC_T42] = p->T42;
        c[TC_T37] = p->T37;
        c[TC_A568] = p->A568;
        c[TC_CS] = p->A562_cs;
        c[TC_NUB] = p->A562_nub;
        c[TC_SSTA1] = 0.31;
        c[TC_CM25] = pow(p->cmu,0.25);
        c[TC_CM75] = pow(p->cmu,0.75);
        c[TC_CM25N] = pow(p->cmu,-0.25);
        c[TC_THIRD] = 1.0/3.0;
        c[TC_TWO3] = 2.0/3.0;
        c[TC_SIXTH] = 1.0/6.0;
        c[TC_FIVE6] = 5.0/6.0;
        c[TC_BUOYC] = (1.0/0.85)*(1.0/p->W1);
        c[TC_BUOYT] = p->W22*(p->W3 - p->W1);
        c[TC_E4] = 0.0001;
        c[TC_E6] = 1.0e-6;
        c[TC_E10] = 1.0e-10;
        c[TC_E12] = 1.0e-12;
        c[TC_E20] = 1.0e-20;
        c[TC_P19] = 1.0e19;
        c[TC_P20] = 1.0e20;
        c[TC_EC1] = 1.8;
        c[TC_E045] = 0.45;
        c[TC_E09] = 0.9;
        c[TC_JDIR] = p->j_dir;
        put1(NA_TC,c.data(),64);

        LOOP
        {
        int m = 0;
        if(p->DF[Im1JK]<0) m |= 1;
        if(p->DF[Ip1JK]<0) m |= 2;
        if(p->j_dir==1 && p->DF[IJm1K]<0) m |= 4;
        if(p->j_dir==1 && p->DF[IJp1K]<0) m |= 8;
        B[offB[NB_TSOL]+IJK] = (unsigned char)m;
        }

        put1(NA_SOL,d->SOLID,N);
        put1(NA_ZN,p->ZN,p->knoz+1+4*mg);

        // the side wall distances: seeds at the wall cells, spread by d = min(d, d_nb + dx_nb) (walldist_sweep, one rank)
        auto sweep = [&](std::vector<double> &W)
        {
            const double big = 1.0e20;
            const int maxit = p->gknox + p->gknoy + 10;

            for(int it=0; it<maxit; ++it)
            {
                double change = 0.0;

                // periodic sides in y: the columns beyond a side are those at the other one
                if(p->periodic2>0 && p->j_dir==1)
                for(i=0; i<p->knox; ++i)
                for(k=0; k<p->knoz; ++k)
                {
                j=0;
                const double w0 = W[IJK];
                j=p->knoy;
                W[IJK] = w0;
                j=p->knoy-1;
                const double w1 = W[IJK];
                j=-1;
                W[IJK] = w1;
                }

                LOOP
                if(p->DF[IJK]>0)
                {
                    double dn = W[IJK];

                    if(p->flag4[Im1JK]>0 && p->DF[Im1JK]>0)
                    dn = MIN(dn, W[Im1JK] + p->DXP[IM1]);

                    if(p->flag4[Ip1JK]>0 && p->DF[Ip1JK]>0)
                    dn = MIN(dn, W[Ip1JK] + p->DXP[IP]);

                    if(p->j_dir==1 && p->flag4[IJm1K]>0 && p->DF[IJm1K]>0)
                    dn = MIN(dn, W[IJm1K] + p->DYP[JM1]);

                    if(p->j_dir==1 && p->flag4[IJp1K]>0 && p->DF[IJp1K]>0)
                    dn = MIN(dn, W[IJp1K] + p->DYP[JP]);

                    if(dn<W[IJK])
                    {
                    change = MAX(change, W[IJK]<0.5*big ? W[IJK]-dn : 1.0);
                    W[IJK] = dn;
                    }
                }

                if(change<=1.0e-12)
                break;
            }
        };

        const long nfull = long(p->imax)*p->jmax*(p->kmax+2);

        if(len[NA_WDH]>0)
        {
            std::vector<double> W(nfull,1.0e20);

            if(p->A519==2)
            {
                bool seeded = false;

                LOOP
                if(p->DF[IJK]>0)
                {
                int w[6];
                nhflow_wall_faces(p,i,j,k,w);

                if(w[0] || w[1])
                W[IJK] = MIN(W[IJK], 0.5*p->DXN[IP]);

                if(w[2] || w[3])
                W[IJK] = MIN(W[IJK], 0.5*p->DYN[JP]);

                if(W[IJK]<1.0e20)
                seeded = true;
                }

                if(seeded)
                sweep(W);
            }

            put1(NA_WDH,W.data(),N);
        }

        if(len[NA_WDS]>0)
        {
            std::vector<double> W(nfull,1.0e20);
            bool seeded = false;

            LOOP
            if(p->DF[IJK]>0)
            {
            int w[6],sw[4];
            nhflow_wall_faces(p,i,j,k,w);
            nhflow_turb_solid(p,d,i,j,k,sw);

            if(w[0] || w[1] || sw[0] || sw[1])
            W[IJK] = MIN(W[IJK], 0.5*p->DXN[IP]);

            if(w[2] || w[3] || sw[2] || sw[3])
            W[IJK] = MIN(W[IJK], 0.5*p->DYN[JP]);

            if(W[IJK]<1.0e20)
            seeded = true;
            }

            if(seeded)
            sweep(W);

            put1(NA_WDS,W.data(),N);
        }

        if(len[NA_TRX]>0 && pflow!=nullptr)
        {
            std::vector<double> t(nfull,1.0);
            pflow->turb_relax_nhflow(p,d,pgc,t.data());
            put1(NA_TRX,t.data(),N);
        }
    }

    // the relaxation zones: the columns, their factors and k x, the wave as harmonics, the bed and ZP for the levels of
    // the targets (z = ZP WL + bed - phimean, iowave::nhflow_precalc_relax)
    for(long q=0; q<NS; ++q)
    I[offI[NI_ZIX]+q] = -1;

    if(nz>0)
    {
        for(long z=0; z<nz; ++z)
        {
        i = zw.ci[z];
        j = zw.cj[z];
        I[offI[NI_ZCI]+z] = i;
        I[offI[NI_ZCJ]+z] = j;
        I[offI[NI_ZIX]+IJ] = int(z);
        B[offB[NB_ZFL]+z] = zw.flag[z];
        }

        put1(NA_ZRG,zw.rg.data(),nz);
        put1(NA_ZRB,zw.rb.data(),nz);
        wave_consts(zw);

        if(zw.irr)
        {
        put1(NA_ICP,zw.comp.data(),9L*zw.M);
        put1(NA_ICS,zw.cs.data(),nz*zw.M);
        put1(NA_ISS,zw.ss.data(),nz*zw.M);
        }

        put1(NA_ZP,p->ZP,p->knoz+1+4*mg);

        wsw = (zw.hs==1 ? 1 : 0) | (zw.us==1 ? 2 : 0) | (zw.vs==1 ? 4 : 0) | (zw.ws==1 ? 8 : 0);

        // the host does not compute the targets (the CPU step of REEF3D_NHFLOW_DEVICE_CHECK does)
        if(getenv("REEF3D_NHFLOW_DEVICE_CHECK")==nullptr)
        pflow->nhflow_device_targets(true);
    }

    // the open edges: the edge cells, the methods of the sides, the open faces of the fluxes
    for(long e=0; e<ne; ++e)
    {
    I[offI[NI_EDG]+3*e]   = wv.ei[e];
    I[offI[NI_EDG]+3*e+1] = wv.ej[e];
    I[offI[NI_EDG]+3*e+2] = wv.es[e];
    }

    if(ne>0)
    for(int e=0; e<5; ++e)
    {
    I[offI[NI_EDM]+e]    = wv.em[e];
    I[offI[NI_EDM]+5+e]  = wv.eq[e];
    I[offI[NI_EDM]+10+e] = wv.ep[e];
    }

    for(size_t e=0; e<ofl.size(); ++e)
    I[offI[NI_OFL]+e] = ofl[e];

    // the curvilinear grid: the normals and lengths of the edge faces
    if(ne>0 && curv)
    {
        std::vector<double> ec(3*ne,0.0);
        for(long e=0; e<ne; ++e)
        {
        ec[3*e] = wv.ecx[e];
        ec[3*e+1] = wv.ecy[e];
        ec[3*e+2] = wv.elen[e];
        }
        if(bits==64) put<double>(NA_ECG,ec.data(),3*ne); else put<float>(NA_ECG,ec.data(),3*ne);
    }

    // the curvilinear grid: the ghost cells of the side walls, the geometry of the columns
    for(size_t e=0; e<pairs.size(); ++e)
    I[offI[NI_PAIR]+e] = pairs[e];

    for(size_t e=0; e<rivs.size(); ++e)
    I[offI[NI_PAIR]+long(pairs.size())+e] = rivs[e];

    if(curv)
    {
        std::vector<double> cg(NHF_CG*NS,0.0);

        auto Q = [&](int a, int b) { return long(a-p->imin)*p->jmax + (b-p->jmin); };
        auto X = [&](int a, int b) { return p->XC2D[Q(a,b)]; };
        auto Y = [&](int a, int b) { return p->YC2D[Q(a,b)]; };
        auto dist = [&](int a, int b, int c, int e) { const double dx = X(c,e)-X(a,b), dy = Y(c,e)-Y(a,b); return sqrt(dx*dx + dy*dy); };

        for(int a=p->imin; a<p->imin+p->imax; ++a)
        for(int b=p->jmin; b<p->jmin+p->jmax; ++b)
        {
            const long q = Q(a,b);
            double *c = cg.data() + NHF_CG*q;
            double nx, ny, l;
            nhflow_curv::normal(p,1,a,b,nx,ny,l);
            c[0] = nx; c[1] = ny; c[4] = p->LEN1[q];
            nhflow_curv::normal(p,2,a,b,nx,ny,l);
            c[2] = nx; c[3] = ny; c[5] = p->LEN2[q];
            c[6] = p->AREA2D[q];
            c[7] = p->SX1[q]; c[8] = p->SY1[q]; c[9] = p->SX2[q]; c[10] = p->SY2[q];

            // nhflow_curv::grad_lim of the computed columns and their first ghost ring
            if(a>=-1 && a<=p->knox && b>=-1 && b<=p->knoy && a-1>=p->imin && a+1<p->imin+p->imax && b-1>=p->jmin && b+1<p->jmin+p->jmax)
            {
            c[11] = dist(a,b,a+1,b);
            c[12] = dist(a-1,b,a,b);
            c[13] = dist(a,b,a,b+1);
            c[14] = dist(a,b-1,a,b);
            double e1x = X(a+1,b)-X(a-1,b), e1y = Y(a+1,b)-Y(a-1,b);
            double e2x = X(a,b+1)-X(a,b-1), e2y = Y(a,b+1)-Y(a,b-1);
            const double l1 = sqrt(e1x*e1x + e1y*e1y), l2 = sqrt(e2x*e2x + e2y*e2y);
            e1x/=l1; e1y/=l1; e2x/=l2; e2y/=l2;
            c[15] = e1x; c[16] = e1y; c[17] = e2x; c[18] = e2y;
            c[19] = e1x*e2y - e1y*e2x;
            }
        }

        // nhflow_curv::lap of the computed columns as a stencil: 25 colourings of a unit field (the offsets -2 .. 2 of a
        // column are 25 different colours)
        slice4 fz(p);
        for(int sa=0; sa<5; ++sa)
        for(int sb=0; sb<5; ++sb)
        {
            for(int a=p->imin; a<p->imin+p->imax; ++a)
            for(int b=p->jmin; b<p->jmin+p->jmax; ++b)
            fz.V[Q(a,b)] = (((a%5)+5)%5==sa && ((b%5)+5)%5==sb) ? 1.0 : 0.0;

            for(int a=0; a<p->knox; ++a)
            for(int b=0; b<p->knoy; ++b)
            {
                const double r = nhflow_curv::lap(p,fz,a,b);
                // the offset of the coloured cell of the stencil of (a, b)
                const int da = ((sa - a)%5 + 5)%5, db = ((sb - b)%5 + 5)%5;
                const int oa = da>2 ? da-5 : da, ob = db>2 ? db-5 : db;
                cg[NHF_CG*Q(a,b) + 20 + 5*(oa+2) + (ob+2)] = r;
            }
        }

        if(bits==64) put<double>(NA_CG,cg.data(),NHF_CG*NS); else put<float>(NA_CG,cg.data(),NHF_CG*NS);
    }

    // the Coriolis parameter of the columns (W 211; constant in time)
    if(fcon)
    {
        std::vector<double> fc(NS,0.0);
        for(long q=0; q<NS; ++q)
        fc[q] = pd->met->Fc.V[q];

        if(bits==64) put<double>(NA_FC,fc.data(),NS); else put<float>(NA_FC,fc.data(),NS);
    }

    // the WENO coefficients of the faces of an index (weno_nug_func: set 0, cell values, the faces i+1/2
    // on the grid lines, as nhflow_reconstruct_weno): qf[6][2],
    // isf[6][3], cf[6]
    {
    weno_nug_func wn(p);
    const int nx = p->knox+8;
    const int ny = p->knoy+8;
    std::vector<double> cx(36L*(p->knox+2*mg+4),0.0), cy(36L*(p->knoy+2*mg+4),0.0);

        for(int r=0; r<nx; ++r)
        for(int m=0; m<6; ++m)
        {
        cx[36*r + 2*m]   = wn.qfx[r][0][m][0];
        cx[36*r + 2*m+1] = wn.qfx[r][0][m][1];
        cx[36*r + 12 + 3*m]   = wn.isfx[r][0][m][0];
        cx[36*r + 12 + 3*m+1] = wn.isfx[r][0][m][1];
        cx[36*r + 12 + 3*m+2] = wn.isfx[r][0][m][2];
        cx[36*r + 30 + m] = wn.cfx[r][0][m];
        }

        if(p->j_dir)
        for(int r=0; r<ny; ++r)
        for(int m=0; m<6; ++m)
        {
        cy[36*r + 2*m]   = wn.qfy[r][0][m][0];
        cy[36*r + 2*m+1] = wn.qfy[r][0][m][1];
        cy[36*r + 12 + 3*m]   = wn.isfy[r][0][m][0];
        cy[36*r + 12 + 3*m+1] = wn.isfy[r][0][m][1];
        cy[36*r + 12 + 3*m+2] = wn.isfy[r][0][m][2];
        cy[36*r + 30 + m] = wn.cfy[r][0][m];
        }

    put1(NA_CX,cx.data(),long(cx.size()));
    put1(NA_CY,cy.data(),long(cy.size()));
    }

    // the smallest horizontal cell of the wet cells (nhflow_timestep::start)
    dxm = 1.0e20;
    dxm_x = dxm_y = 1.0e10;

    LOOP
    WETDRY
    {
    dxm_x = MIN(dxm_x, p->geo_curv==1 ? nhflow_curv::width1(p,i,j) : p->DXN[IP]);
    dxm_y = MIN(dxm_y, p->geo_curv==1 ? nhflow_curv::width2(p,i,j) : p->DYN[JP]);

    double dx = p->DXN[IP];

    if(p->j_dir==1 && p->knoy>1)
    dx = MIN(p->DXN[IP],p->DYN[JP]);

    // the curvilinear grid: the widths of the cell across its faces
    if(p->geo_curv==1)
    dx = MIN(nhflow_curv::width1(p,i,j),nhflow_curv::width2(p,i,j));

    dxm = MIN(dxm,dx);
    }
}

nhflow_device::~nhflow_device()
{
    delete rmg;
    delete srmg;
    if(owns_be)
    delete be;
    delete H0;
}

std::string nhflow_device::name() const
{
    return be!=nullptr ? be->name() : "none";
}

std::string nhflow_device::profile_report(double steps) const
{
    std::string r = be!=nullptr ? be->profile_report(steps) : std::string();

    if(rmg!=nullptr)
    {
    const std::string q = rmg->profile_report();
    if(!q.empty())
    r += "  the solve (REEFMG_DEVICE_PROFILE), all steps:\n"+q;
    }

    if(srmg!=nullptr)
    {
    const std::string q = srmg->profile_report();
    if(!q.empty())
    r += "  the eta solve (REEFMG_DEVICE_PROFILE), all steps:\n"+q;
    }

    return r;
}

double nhflow_device::busy_time() const
{
    return be!=nullptr ? be->busy() : 0.0;
}

int nhflow_device::ghost_entries() const
{
    long s=0;
    for(long x : gn)
    s += x;
    return int(s);
}

long nhflow_device::ghost_entries_step() const
{
    long s=0;
    for(int g=0; g<NG_N; ++g)
    s += gfull ? gn[g] : gnt[g];
    return s;
}

// ---------------------------------------------------------------------------------------------------------------------
// the ghost cell lists: the routine of the CPU on probe fields
// ---------------------------------------------------------------------------------------------------------------------

bool nhflow_device::probe(lexer *p, ghostcell *pgc, int g, std::string &err)
{
    static const char *names[NG_N] = {"U (start4V 10)","V (start4V 11)","W (start4V 12)","UH (start4V 14)","VH (start4V 15)",
                                      "WH (start4V 16)","FEx (start1V 14)","Fx (start1V 10)","Fx (start1V 11)","Fx (start1V 12)",
                                      "FEy (start2V 14)","Fy (start2V 10)","Fy (start2V 11)","Fy (start2V 12)",
                                      "Fz (start3V 10)","Fz (start3V 11)","Fz (start3V 12)",
                                      "eta (gcsl_start4)","detadt (gcsl_start4 1)","omegaF (start7S 17)",
                                      "P (start7P 540)","wet (gcsl_start4Vint 50)",
                                      "KIN (start20V 20)","EPS (start30V 30)","EV (start24V 24)"};

    // the flags (an int slice, ghostcell::gcsl_start4Vint 50): copies only
    if(g==NG_WET)
    {
        const long n = NS;
        std::vector<int> z(n,0), a(n), b(n);
        for(long q=0; q<n; ++q)
        {
        a[q] = int(q+1);
        b[q] = 2*int(q+1)+1;
        }

        pgc->gcsl_start4Vint(p,z.data(),50);
        pgc->gcsl_start4Vint(p,a.data(),50);
        pgc->gcsl_start4Vint(p,b.data(),50);

        std::vector<int> L;
        std::vector<double> C;
        long bad = 0;

        for(long q=0; q<n; ++q)
        {
            if(z[q]==0 && a[q]==int(q+1) && b[q]==2*int(q+1)+1)
            continue;

            if(z[q]!=0 || a[q]<1 || a[q]>n || b[q]!=2*a[q]+1)
            {
            ++bad;
            continue;
            }

            const long sq = a[q]-1;
            L.push_back(int(q));
            L.push_back(int(sq));
            C.push_back(0.0);
            C.push_back(1.0);
        }

        // one pass: no source is a target
        std::vector<char> tgt(n,0);
        for(size_t e=0; e<L.size()/2; ++e)
        tgt[L[2*e]] = 1;
        for(size_t e=0; e<L.size()/2; ++e)
        if(tgt[L[2*e+1]])
        ++bad;

        if(bad>0)
        {
        err = std::string("the ghost cells of ")+names[g]+" are not copies of other cells in one pass ("+std::to_string(bad)+" cells)";
        return false;
        }

        gn[g] = gnt[g] = long(L.size()/2);
        probe_l[g] = L;
        probe_c[g] = C;
        return true;
    }

    // gcval of eta (nhflow_fsf_f): 50 + F 50
    const int gcval_eta = 50 + p->F50;

    long n = 0;
    std::function<void(double*)> run;

    if(g<=NG_WH || (g>=NG_FXE && g<=NG_FZW))
    {
        n = long(p->imax)*long(p->jmax)*long(p->kmax+2);
        static const int gcv[NG_FZW+1] = {10,11,12,14,15,16, 14,10,11,12, 14,10,11,12, 10,11,12};
        const int v = gcv[g];

        // the curvilinear grid: start4V pairs U (UH) with the V (VH) that follows in the same step (nhflow_curv::pair_bc);
        // the probe arrays are not a pair (another step number), the pairs are nhk_pair (pair_list)
        if(g<=NG_WH)
        run = [=](double *f){static int pc = 0; const int c = p->count; if(p->geo_curv==1) p->count = -1000000000 - (++pc%100000000); pgc->start4V(p,f,v); p->count = c;};
        else
        if(g<=NG_FXW)
        run = [=](double *f){pgc->start1V(p,f,v);};
        else
        if(g<=NG_FYW)
        run = [=](double *f){pgc->start2V(p,f,v);};
        else
        run = [=](double *f){pgc->start3V(p,f,v);};
    }

    if(g==NG_OMF)
    {
        n = long(p->imax)*long(p->jmax)*long(p->kmaxF+2);
        run = [=](double *f){pgc->start7S(p,f,17);};
    }

    if(g==NG_P)
    {
        n = long(p->imax)*long(p->jmax)*long(p->kmax+2);
        run = [=](double *f){pgc->start7P(p,f,540);};
    }

    // the turbulence model
    if(g==NG_KIN || g==NG_EPS || g==NG_EVT)
    {
        n = long(p->imax)*long(p->jmax)*long(p->kmax+2);

        if(g==NG_KIN)
        run = [=](double *f){pgc->start20V(p,f,20);};
        if(g==NG_EPS)
        run = [=](double *f){pgc->start30V(p,f,30);};
        if(g==NG_EVT)
        run = [=](double *f){pgc->start24V(p,f,24);};
    }

    if(g==NG_ETA || g==NG_DET)
    {
        n = long(p->imax)*long(p->jmax);
        const int v = g==NG_ETA ? gcval_eta : 1;
        run = [=](double *f)
        {
            slice4 s(p);
            std::memcpy(s.V,f,sizeof(double)*size_t(n));
            pgc->gcsl_start4(p,s,v);
            std::memcpy(f,s.V,sizeof(double)*size_t(n));
        };
    }

    // periodic sides in y: the edge cells of the sides (under the bed, over the surface, beyond x), which the cross terms of
    // the implicit diffusion read (ghostcell::start4V_edges in nhflow_idiff, nhflow_idiff_scalar)
    if(p->periodic2>0 && p->j_dir==1
       && ((dif && (g==NG_UH || g==NG_VH || g==NG_WH)) || g==NG_KIN || g==NG_EPS))
    {
        const std::function<void(double*)> cells = run;
        run = [=](double *f){cells(f); pgc->start4V_edges(p,f);};
    }

    std::vector<double> z(n,0.0), a(n), b(n);

    for(long q=0; q<n; ++q)
    {
    a[q] = double(q+1);
    b[q] = double(q+1)*double(q+1);
    }

    // the open edges (B 520 methods 3-6, ghostcell::start1V, start2V with inflow / outflow 1): the fluxes of their
    // boundary faces come from the ghost cells of the state (UH U + the pressure of the level, VH U, WH U; FEx = UH),
    // which the lists cannot copy (nhk_oflux).  The continuity fluxes (start1V, start2V 14) show these faces: probed
    // with UH (VH) set to the number of the cell, the face takes the number of the cell it reads
    const bool openx = p->open_xm==1 || p->open_xp==1;
    const bool openy = p->open_ym==1 || p->open_yp==1;
    const int odir = (g>=NG_FXE && g<=NG_FXW) ? 1 : ((g>=NG_FYE && g<=NG_FYW) ? 2 : 0);

    if((g==NG_FXE && openx) || (g==NG_FYE && openy))
    {
        if(long(ofmark.size())!=n)
        ofmark.assign(n,0);

        double *st = (g==NG_FXE) ? pd->UH : pd->VH;
        std::vector<double> save(st,st+n), r1(n,0.0), r2(n,0.0);

        for(long q=0; q<n; ++q)
        st[q] = double(q+1);
        run(r1.data());

        for(long q=0; q<n; ++q)
        st[q] = 2.0*double(q+1);
        run(r2.data());

        std::copy(save.begin(),save.end(),st);

        long bado = 0;

        for(long q=0; q<n; ++q)
        {
            const double dr = r2[q] - r1[q];

            if(dr==0.0)
            continue;

            const long c = std::llround(dr) - 1;

            if(c<0 || c>=N || q>=N || fabs(r1[q]-double(c+1))>1.0e-9*double(c+1))
            {
            ++bado;
            continue;
            }

            const int ii = int(q / (long(p->kmax)*p->jmax)) + p->imin;
            const int jj = int((q / p->kmax) % p->jmax) + p->jmin;
            const int kk = int(q % p->kmax) + p->kmin;
            const int ic = int(c / (long(p->kmax)*p->jmax)) + p->imin;
            const int jc = int((c / p->kmax) % p->jmax) + p->jmin;
            const int kc = int(c % p->kmax) + p->kmin;

            int id = ii, jd = jj;

            if(g==NG_FXE)
            {
            if(jc!=jj || kc!=kk || (ic!=ii && ic!=ii+1)) {++bado; continue;}
            id = (ic==ii) ? ii+1 : ii;
            }
            else
            {
            if(ic!=ii || kc!=kk || (jc!=jj && jc!=jj+1)) {++bado; continue;}
            jd = (jc==jj) ? jj+1 : jj;
            }

            ofmark[q] |= (g==NG_FXE) ? 1 : 2;
            ofl.push_back(int(q));
            ofl.push_back(int(c));
            ofl.push_back((ic-p->imin)*p->jmax + (jc-p->jmin));
            ofl.push_back((id-p->imin)*p->jmax + (jd-p->jmin));
            ofl.push_back(g==NG_FXE ? 0 : 1);
        }

        if(bado>0)
        {
        err = std::string("the fluxes of the boundary faces of an open edge (")+names[g]+") read other cells than a ghost cell next to the face ("+std::to_string(bado)+" faces)";
        return false;
        }
    }

    // the walls of the fluxes of U and V take the pressure of eta (ghostcell::start1V 10, start2V 11): probed with a
    // level that is nowhere 0, so that every such face shows it
    std::vector<double> esave;

    if(g==NG_FXU || g==NG_FYV)
    {
    esave.assign(pd->eta.V,pd->eta.V+NS);
    for(long q=0; q<NS; ++q)
    pd->eta.V[q] = 1.0e-3*double(1 + q%97);
    }

    run(z.data());
    run(a.data());
    run(b.data());

    std::vector<int> L;
    std::vector<double> C;
    std::vector<char> tgt(n,0);
    long bad=0;

    // the cells of the arrays of the device: N (NF, NS) numbers
    const long nd = (g==NG_OMF || g==NG_P) ? NF : ((g==NG_ETA || g==NG_DET) ? NS : N);

    for(long q=0; q<n; ++q)
    {
        const double qa = double(q+1);
        const double qb = qa*qa;

        // the boundary faces of an open edge (nhk_oflux)
        if(odir>0 && q<long(ofmark.size()) && (ofmark[q]&odir)!=0)
        continue;

        if(z[q]==0.0 && a[q]==qa && b[q]==qb)
        continue;

        const double c0 = z[q];
        const double da = a[q] - c0;
        const double db = b[q] - c0;
        long s = -1;
        double c1 = 0.0;

        if(da!=0.0 || db!=0.0)
        {
            const double r = fabs(da);
            s = long(std::llround(r)) - 1;
            c1 = da>0.0 ? 1.0 : -1.0;

            const double sa = double(s+1);

            if(s<0 || s>=n || fabs(r-sa)>1.0e-9*sa || fabs(db - c1*sa*sa)>1.0e-9*sa*sa)
            {
            ++bad;
            continue;
            }
        }

        if(q>=nd || s>=nd)
        {
        ++bad;
        continue;
        }

        // a value that is not a copy and not 0: the pressure of the wall in the fluxes of U and V (the state of eta),
        // with the cells of ghostcell::start1V/2V; anything else depends on the state in a way the lists do not know
        if(c1==0.0 && c0!=0.0)
        {
            if(g!=NG_FXU && g!=NG_FYV)
            {
            ++bad;
            continue;
            }

            const int kk = int(q % p->kmax) + p->kmin;
            const int jj = int((q / p->kmax) % p->jmax) + p->jmin;
            const int ii = int(q / (long(p->kmax)*p->jmax)) + p->imin;
            int ie=ii, je=jj, id=ii, jd=jj;

            if(g==NG_FXU)
            {
            if(ii<p->knox/2) {ie=ii; id=ii+1;}
            else             {ie=ii+1; id=ii;}
            }
            else
            {
            if(jj<p->knoy/2) {je=jj; jd=jj+1;}
            else             {je=jj+1; jd=jj;}
            }

            const long qe = long(ie-p->imin)*p->jmax + (je-p->jmin);
            const long qd = long(id-p->imin)*p->jmax + (jd-p->jmin);
            const double gg = fabs(p->W22);
            const double e = pd->eta.V[qe];
            const double dd = (g==NG_FXU) ? pd->dfx.V[qd] : pd->dfy.V[qd];
            const double v = 0.5*gg*e*e + gg*e*dd;
            (void)kk;

            // to round-off: the compiler may form the sum with or without fused multiply-add here and in ghostcell::start1V
            if(fabs(v-c0)>1.0e-12*fabs(c0))
            {
            ++bad;
            continue;
            }

            std::vector<int> &W = (g==NG_FXU) ? gwx : gwy;
            W.push_back(int(q));
            W.push_back(int(qe));
            W.push_back(int(qd));
            continue;
        }

        L.push_back(int(q));
        L.push_back(int(s));
        C.push_back(c0);
        C.push_back(c1);
        tgt[q] = 1;
    }

    if(!esave.empty())
    std::copy(esave.begin(),esave.end(),pd->eta.V);

    if(bad>0)
    {
    err = std::string("the ghost cells of ")+names[g]+" are not copies of other cells or depend on the state ("+std::to_string(bad)+" cells)";
    return false;
    }

    gn[g] = long(L.size()/2);
    gnt[g] = gn[g];

    for(size_t e=0; e<L.size()/2; ++e)
    if(L[2*e+1]>=0 && tgt[L[2*e+1]])
    gtwo[g] = 1;

    // the layers of ghost cells above and below the columns that no kernel of the step reads go to the end of the list,
    // and the step runs only the front (gnt); pull and the check mode run all of it.  Cells: U, V, W k = -1 .. knoz
    // (nhk_fz), UH, VH, WH none (the kernels read them at k = 0 .. knoz-1 only), the fluxes of the x- and y-faces none,
    // those of the z-faces k = -1 .. knoz-1 (all, nhk_mom), omegaF the nodes 0 .. knoz.  Lists where a source is also a
    // target keep all, and so does P: the beach relaxes P after its ghost cells (P_relax), so that a later copy would
    // not be what the CPU has there.
    if(!gtwo[g] && g!=NG_ETA && g!=NG_DET && g!=NG_P)
    {
        int klo = 0, khi = p->knoz-1;

        if(g==NG_U || g==NG_V || g==NG_W)
        {klo = -1; khi = p->knoz;}

        // the turbulence model reads k, epsilon / omega, the eddy viscosities and the extra stresses at k - 1 .. k + 1
        if(g==NG_KIN || g==NG_EPS || g==NG_EVT)
        {klo = -1; khi = p->knoz;}

        // the implicit diffusion reads the momenta of the stage input at k - 1 .. k + 1 (the cross terms, A 513 2)
        if(dif && (g==NG_UH || g==NG_VH || g==NG_WH))
        {klo = -1; khi = p->knoz;}

        if(g>=NG_FZU && g<=NG_FZW)
        {klo = -1; khi = p->knoz-1;}

        if(g==NG_OMF)
        {klo = 0; khi = p->knoz;}

        const long km = (g==NG_OMF) ? p->kmaxF : p->kmax;
        std::vector<int> Lk, Ld;
        std::vector<double> Ck, Cd;

        for(size_t e=0; e<L.size()/2; ++e)
        {
            const int k = int(L[2*e]%km) + p->kmin;
            const bool keep = (k>=klo && k<=khi);
            std::vector<int> &LL = keep ? Lk : Ld;
            std::vector<double> &CC = keep ? Ck : Cd;
            LL.push_back(L[2*e]); LL.push_back(L[2*e+1]);
            CC.push_back(C[2*e]); CC.push_back(C[2*e+1]);
        }

        gnt[g] = long(Lk.size()/2);
        L = Lk;
        L.insert(L.end(),Ld.begin(),Ld.end());
        C = Ck;
        C.insert(C.end(),Cd.begin(),Cd.end());
    }

    if(gtwo[g])
    gtmax = MAX(gtmax,gn[g]);

    probe_l[g] = L;
    probe_c[g] = C;

    return true;
}

// ---------------------------------------------------------------------------------------------------------------------
// state to and from the device
// ---------------------------------------------------------------------------------------------------------------------

// a loop over the entries of a large array in the threads of the host (host_par), not within nhf_jobs
namespace
{
thread_local bool nhf_injob = false;

template<class T> void nhf_range(long n, T &&f)
{
    if(n<65536 || nhf_injob)
    {
    f(0L,n);
    return;
    }

    const int m = int((n+2047)/2048);
    host_par(m,[&](int a, int b){ f(2048L*a,std::min(2048L*b,n)); });
}
}

// the arrays of the step between the device and the CPU object, one job each (nhflow_device::si_push, si_pull)
void nhf_jobs(const std::vector<std::function<void()>> &J, long n)
{
    if(n<65536)
    {
        for(const auto &f : J)
        f();
        return;
    }

    // (host_par divides 32 and more)
    host_par(32*int(J.size()),[&](int a, int b)
    {
        nhf_injob = true;
        for(int q=a; q<b; ++q)
        if(q%32==0)
        J[q/32]();
        nhf_injob = false;
    });
}

template<class R> void nhflow_device::put(int a, const double *v, long n)
{
    R *f = (R*)F + offF[a];
    nhf_range(n,[&](long q0, long q1)
    {
    for(long q=q0; q<q1; ++q)
    f[q] = R(v[q]);
    });
}

template<class R> void nhflow_device::get(int a, double *v, long n) const
{
    const R *f = (const R*)F + offF[a];
    nhf_range(n,[&](long q0, long q1)
    {
    for(long q=q0; q<q1; ++q)
    v[q] = double(f[q]);
    });
}

// (the semi-implicit step, nhflow_device_si.cpp)
template void nhflow_device::put<float>(int,const double*,long);
template void nhflow_device::put<double>(int,const double*,long);
template void nhflow_device::get<float>(int,double*,long) const;
template void nhflow_device::get<double>(int,double*,long) const;

template<class R> void nhflow_device::put_all(lexer *p, fdm_nhf *d)
{
    put<R>(NA_E0,d->eta.V,NS);
    put<R>(NA_E1,d->eta.V,NS);
    if(rk==3)
    put<R>(NA_E2,d->eta.V,NS);
    put<R>(NA_WL,d->WL.V,NS);
    put<R>(NA_DET,d->detadt.V,NS);

    put<R>(NA_U,d->U,N);
    put<R>(NA_V,d->V,N);
    put<R>(NA_W,d->W,N);

    for(int s=0; s<rk; ++s)
    {
    put<R>(NA_UH0+3*s,d->UH,N);
    put<R>(NA_VH0+3*s,d->VH,N);
    put<R>(NA_WH0+3*s,d->WH,N);
    }

    put<R>(NA_OMF,d->omegaF,NF);

    if(nh)
    put<R>(NA_P,d->P,NF);

    // the turbulence model
    if(tm>0)
    {
    put<R>(NA_KIN,tkin,N);
    put<R>(NA_EPS,teps,N);
    put<R>(NA_KN,tkn,N);
    put<R>(NA_EN,ten,N);
    put<R>(NA_EV,d->EV,N);
    put<R>(NA_EV0,d->EV0,N);

    if(offF[NA_EVH+1]>offF[NA_EVH] && d->EVH!=nullptr)
    put<R>(NA_EVH,d->EVH,N);

    if(tqon)
    for(int m=0; m<6; ++m)
    {
    R *f = (R*)F + offF[NA_TQ] + long(m)*N;
    for(long q=0; q<N; ++q)
    f[q] = R(ttq[m][q]);
    }
    }
}

void nhflow_device::push(lexer *p, fdm_nhf *d)
{
    std::string err;
    be->sync(err);

    if(bits==64)
    put_all<double>(p,d);
    else
    put_all<float>(p,d);

    for(long q=0; q<NS; ++q)
    {
    B[offB[NB_DRY]+q] = 0;
    B[offB[NB_WET]+q]  = p->wet[q]!=0 ? 1 : 0;
    B[offB[NB_DEEP]+q] = p->deep[q]!=0 ? 1 : 0;
    }

    if(tm>0)
    {
    for(long q=0; q<NS; ++q)
    B[offB[NB_WETN]+q] = twetn[q]<0 ? 2 : (twetn[q]!=0 ? 1 : 0);

    B[offB[NB_TFLAG]] = 0;
    }
}

template<class R> void nhflow_device::get_all(lexer *p, fdm_nhf *d, bool all)
{
    get<R>(NA_E0,d->eta.V,NS);
    get<R>(NA_WL,d->WL.V,NS);
    get<R>(NA_DET,d->detadt.V,NS);

    // the wet and deep flags of the device (wetdry)
    for(long q=0; q<NS; ++q)
    {
    p->wet[q]  = B[offB[NB_WET]+q];
    p->deep[q] = B[offB[NB_DEEP]+q];
    }

    if(!all)
    return;

    get<R>(NA_U,d->U,N);
    get<R>(NA_V,d->V,N);
    get<R>(NA_W,d->W,N);
    get<R>(NA_UH0,d->UH,N);
    get<R>(NA_VH0,d->VH,N);
    get<R>(NA_WH0,d->WH,N);
    get<R>(NA_OMF,d->omegaF,NF);

    if(nh)
    get<R>(NA_P,d->P,NF);

    // the pressure of the semi-implicit step, with its ghost cells (nhflow_momentum_SI::nh_solve)
    if(cnh && !nopress)
    {
    std::vector<double> ph(N);
    get<R>(NA_CPH,ph.data(),N);
    int i,j,k;

    FLOOP
    d->P[FIJK] = 0.0;

    SLICELOOP4
    for(k=0; k<p->knoz; ++k)
    d->P[FIJK] = p->W1*ph[IJK];

    if(spgc!=nullptr)
    spgc->start7P(p,d->P,540);
    }

    // wave breaking: the viscosity, the flags
    if(brk)
    {
    get<R>(NA_VB,d->vb.V,NS);

    int i,j;
    SLICELOOP4
    {
    d->breaking(i,j) = B[offB[NB_BRF]+IJ];
    if(p->A550==1)
    d->breaklog(i,j) = d->breaking(i,j)>0 ? 1 : 0;
    }
    }

    // the semi-implicit step: the algebraic eddy viscosity (A 547), the tracers and the density
    if(si!=nullptr && tm==0 && (p->A547_c>0.0 || p->A547_nu0>0.0))
    get<R>(NA_EV,d->EV,N);

    if(si!=nullptr)
    tr_pull(p,d);

    // the turbulence model
    if(tm>0)
    {
    get<R>(NA_KIN,tkin,N);
    get<R>(NA_EPS,teps,N);
    get<R>(NA_KN,tkn,N);
    get<R>(NA_EN,ten,N);
    get<R>(NA_EV,d->EV,N);
    get<R>(NA_EV0,d->EV0,N);

    if(offF[NA_EVH+1]>offF[NA_EVH] && d->EVH!=nullptr)
    get<R>(NA_EVH,d->EVH,N);

    if(tqon)
    for(int m=0; m<6; ++m)
    {
    const R *f = (const R*)F + offF[NA_TQ] + long(m)*N;
    for(long q=0; q<N; ++q)
    ttq[m][q] = double(f[q]);
    }

    if(d->KIN!=nullptr)
    std::memcpy(d->KIN,tkin,sizeof(double)*size_t(N));

    for(long q=0; q<NS; ++q)
    twetn[q] = B[offB[NB_WETN]+q]==2 ? -1 : int(B[offB[NB_WETN]+q]);
    }
}

void nhflow_device::pull(lexer *p, fdm_nhf *d, bool all)
{
    // the layers of ghost cells the step leaves out (gnt), from the state as it is now: for the CPU (output); the
    // device does not read them
    if(all && !gfull)
    {
    ghost(NG_U,NA_U,true);
    ghost(NG_V,NA_V,true);
    pair(NA_U,NA_V);
    ghost(NG_W,NA_W,true);
    ghost(NG_UH,NA_UH0,true);
    ghost(NG_VH,NA_VH0,true);
    pair(NA_UH0,NA_VH0);
    ghost(NG_WH,NA_WH0,true);
    ghost(NG_OMF,NA_OMF,true);

        if(tm>0)
        {
        ghost(NG_KIN,NA_KIN,true);
        ghost(NG_EPS,NA_EPS,true);
        ghost(NG_EVT,NA_EV,true);
        ghost(NG_EVT,NA_EV0,true);
        }
    }

    const auto t0 = std::chrono::steady_clock::now();
    std::string err;
    be->sync(err);
    ++nsync;

    if(bits==64)
    get_all<double>(p,d,all);
    else
    get_all<float>(p,d,all);

    twait += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
}

// ---------------------------------------------------------------------------------------------------------------------
// REEF3D::CORAL (Z 40) on the host beside the device
// ---------------------------------------------------------------------------------------------------------------------

// the columns of the cells within w around those of the points, as IJ
void nhflow_device::around(lexer *p, const std::vector<double> &xyz, int w, std::vector<int> &c) const
{
    std::vector<unsigned char> m(NS,0);
    int i,j;

    for(size_t q=0; q+2<xyz.size(); q+=3)
    {
        const int ii = p->posc_i(xyz[q]), jj = p->j_dir==1 ? p->posc_j(xyz[q+1]) : 0;

        // (the ghost columns next to the grid: the interpolation at a side)
        for(i=std::max(ii-w,-1); i<=std::min(ii+w,p->knox); ++i)
        for(j=p->j_dir==1 ? std::max(jj-w,-1) : 0; j<=(p->j_dir==1 ? std::min(jj+w,p->knoy) : 0); ++j)
        m[IJ] = 1;
    }

    c.clear();
    for(long q=0; q<NS; ++q)
    if(m[q]!=0)
    c.push_back(int(q));
}

// U, V, W of the columns c and the heights of their cells at the level of the input of the last stage, which the CPU step
// leaves in ZSP (sigma_update of phase_F); the semi-implicit step and a turbulence model: at the level of the state
template<class R> void nhflow_device::get_points(lexer *p, fdm_nhf *d, const std::vector<int> &c)
{
    const R *const f[3] = {(const R*)F + offF[NA_U], (const R*)F + offF[NA_V], (const R*)F + offF[NA_W]};
    double *const v[3] = {d->U,d->V,d->W};
    const R *const e = si==nullptr && tm==0 ? (const R*)F + offF[NA_E0+rk-1] : nullptr;
    const int kd = p->kmax;
    int k;

    for(int q : c)
    {
        const long at = long(q)*kd;

        for(int m=0; m<3; ++m)
        for(int kk=0; kk<kd; ++kk)
        v[m][at+kk] = double(f[m][at+kk]);

        const double wl = e!=nullptr ? double(e[q]) + d->depth.V[q] : d->WL.V[q];
        for(k=-1; k<=p->knoz; ++k)
        p->ZSP[at+k-p->kmin] = p->ZP[k+increment::marge]*wl + d->bed.V[q];
    }
}

void nhflow_device::points(lexer *p, fdm_nhf *d, const std::vector<double> &xyz)
{
    // all ghost cells of the velocities (pull)
    if(!gfull)
    {
    ghost(NG_U,NA_U,true);
    ghost(NG_V,NA_V,true);
    pair(NA_U,NA_V);
    ghost(NG_W,NA_W,true);
    }

    // waits for the step; the level
    pull(p,d,false);

    around(p,xyz,2,xco);

    if(bits==64)
    get_points<double>(p,d,xco);
    else
    get_points<float>(p,d,xco);
}

// the set x of the forces: first 0 in the cells of its last values
template<class R> void nhflow_device::put_nets(const std::vector<double> *x)
{
    for(int m=0; m<3; ++m)
    {
        R *f = (R*)F + offF[NA_XU0+3*xset+m];

        for(const auto &c : xce[xset])
        std::fill(f+c.first,f+c.first+c.second,R(0));

        for(const auto &c : xcn)
        for(int q=c.first; q<c.first+c.second; ++q)
        f[q] = R(x[m][q]);
    }
}

void nhflow_device::net_forces(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!xnets)
    return;

    // nothing of the last step may still read the set (the time step control has waited for it)
    std::string err;
    be->sync(err);

    for(auto &x : xfo)
    if(x.empty())
    x.assign(N,0.0);

    // the heights of the cells at the level of the step around the points
    momentum_sink::nhflow_points(xpt);
    around(p,xpt,4,xco);
    int k;
    for(int q : xco)
    {
        const long at = long(q)*p->kmax;
        for(k=0; k<p->knoz; ++k)
        p->ZSP[at+k-p->kmin] = p->ZP[k+increment::marge]*d->WL.V[q] + d->bed.V[q];
    }

    // the forces on the cells, in arrays of their own (the check mode: fdm_nhf holds those of the CPU step)
    double *const e[3] = {d->Fext,d->Gext,d->Hext};
    d->Fext = xfo[0].data();
    d->Gext = xfo[1].data();
    d->Hext = xfo[2].data();
    momentum_sink::nhflow(p,d,pgc);
    d->Fext = e[0];
    d->Gext = e[1];
    d->Hext = e[2];
    momentum_sink::nhflow_cells(xcn);

    xset = 1-xset;

    if(bits==64)
    put_nets<double>(xfo);
    else
    put_nets<float>(xfo);

    for(auto &x : xfo)
    for(const auto &c : xcn)
    std::fill(x.begin()+c.first,x.begin()+c.first+c.second,0.0);

    xce[xset] = xcn;

    // after a restart (I 45) there is no step before: its first stage takes the forces of the checkpoint too
    if(xfirst && p->I45==1)
    {
        xset = 1-xset;
        for(int m=0; m<3; ++m)
        if(bits==64)
        std::copy_n((double*)F+offF[NA_XU0+3*(1-xset)+m],N,(double*)F+offF[NA_XU0+3*xset+m]);
        else
        std::copy_n((float*)F+offF[NA_XU0+3*(1-xset)+m],N,(float*)F+offF[NA_XU0+3*xset+m]);
        xce[xset] = xcn;
    }
    xfirst = false;
}

// ---------------------------------------------------------------------------------------------------------------------
// the step
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::run(int kernel, nhf_host_par &H)
{
    if(nhf_items(kernel,H)<=0)
    return;

    ++nlaunch;

    if(rec!=nullptr && rec->on)
    {
    rec->qk[lane].push_back(kernel);
    {
    static_assert(sizeof(nhf_host_par)%sizeof(double)==0,"nhf_host_par in doubles");
    std::vector<double> &v = rec->qp[lane];
    const size_t o = v.size();
    v.resize(o+sizeof(nhf_host_par)/sizeof(double));
    std::memcpy(v.data()+o,&H,sizeof(nhf_host_par));
    }
    ++rec->held;
    return;
    }

    be->launch(kernel,H);
}

// the launches held back: every round the kernel next in line for the most grids, one batch of it for those grids; every
// grid's launches stay in their order
void nhf_rec::flush()
{
    if(held==0 || be==nullptr)
    return;

    const bool was = on;
    on = false;

    const int L = int(qk.size());
    std::vector<size_t> pos(L,0);
    std::vector<const nhf_host_par*> P;
    P.reserve(L);

    while(true)
    {
        int best = -1, bn = 0;

        for(int l=0; l<L; ++l)
        if(pos[l]<qk[l].size())
        {
            const int k = qk[l][pos[l]];
            if(k==best)
            continue;
            int c = 0;
            for(int m=0; m<L; ++m)
            if(pos[m]<qk[m].size() && qk[m][pos[m]]==k)
            ++c;
            if(c>bn)
            {
            bn = c;
            best = k;
            }
        }

        if(best<0)
        break;

        P.clear();
        for(int l=0; l<L; ++l)
        if(pos[l]<qk[l].size() && qk[l][pos[l]]==best)
        {
        P.push_back(reinterpret_cast<const nhf_host_par*>(qp[l].data()+pos[l]*(sizeof(nhf_host_par)/sizeof(double))));
        ++pos[l];
        }

        be->launch_batch(best,P.data(),int(P.size()));
        ++batches;
    }

    for(auto &v : qk)
    v.clear();
    for(auto &v : qp)
    v.clear();
    held = 0;
    on = was;
}

void nhflow_device::cells(nhf_host_par &H, int i0, int i1, int j0, int j1, int k0, int k1)
{
    H.i0 = i0;
    H.j0 = j0;
    H.k0 = k0;
    H.ni = MAX(i1-i0,0);
    H.nj = MAX(j1-j0,0);
    H.nk = MAX(k1-k0,0);
}

void nhflow_device::columns(nhf_host_par &H)
{
    cells(H,0,H.knox,0,H.knoy,0,1);
}

// one ghost cell list on the array a
// the list of g on the array a: the entries the step needs (gnt; all with gfull), or (rest) only the others, the layers
// no kernel reads (for pull: they do not change what the device computes)
void nhflow_device::ghost(int g, int a, bool rest, long off)
{
    if(rest && (gfull || gtwo[g]))
    return;

    const long e0 = rest ? gnt[g] : 0;
    const long n = rest ? gn[g]-gnt[g] : (gfull ? gn[g] : gnt[g]);

    if(n<=0)
    return;

    nhf_host_par H = *H0;
    H.n = int(n);
    H.a[0] = int(offF[a] + off);
    H.a[1] = int(offI[NI_GL] + gl[g] + 2*e0);
    H.a[2] = int(offF[NA_GC] + gc[g] + 2*e0);
    H.a[3] = int(offF[NA_GT]);

    if(gtwo[g])
    {
    run(NHK_ghost_a,H);
    run(NHK_ghost_b,H);
    }
    else
    run(NHK_ghost,H);
}

// the lists g[] of the step on the arrays a[] (different arrays: the order does not matter), the one-pass lists up to six
// in one launch (nhk_ghostm)
void nhflow_device::ghosts(const int *g, const int *a, int m)
{
    int fg[6], fa[6];
    int nf = 0;

    auto send = [&]()
    {
        if(nf==1)
        ghost(fg[0],fa[0]);

        if(nf>1)
        {
        nhf_host_par H = *H0;
        long tot = 0;

        for(int t=0; t<6; ++t)
        {
        const long n = t<nf ? (gfull ? gn[fg[t]] : gnt[fg[t]]) : 0;
        H.a[4*t]   = t<nf ? int(offF[fa[t]]) : 0;
        H.a[4*t+1] = t<nf ? int(offI[NI_GL] + gl[fg[t]]) : 0;
        H.a[4*t+2] = t<nf ? int(offF[NA_GC] + gc[fg[t]]) : 0;
        H.a[4*t+3] = int(n);
        tot += n;
        }

        H.n = int(tot);
        run(NHK_ghostm,H);
        }

        nf = 0;
    };

    for(int t=0; t<m; ++t)
    {
        const long n = gfull ? gn[g[t]] : gnt[g[t]];

        if(n<=0)
        continue;

        if(!fuse || gtwo[g[t]])
        {
        ghost(g[t],a[t]);
        continue;
        }

        fg[nf] = g[t];
        fa[nf] = a[t];
        ++nf;

        if(nf==6)
        send();
    }

    send();
}

bool nhflow_device::one_queue()
{
    static const bool on = getenv("REEF3D_NHFLOW_DEVICE_ONEQUEUE")==nullptr || atoi(getenv("REEF3D_NHFLOW_DEVICE_ONEQUEUE"))!=0;
    return on;
}

bool nhflow_device::early()
{
    static const bool on = getenv("REEF3D_NHFLOW_DEVICE_EARLY")==nullptr || atoi(getenv("REEF3D_NHFLOW_DEVICE_EARLY"))!=0;
    return on;
}

// before a solve on the REEFMG device: with one queue for both the launches so far are committed and the solve follows
// them; with two queues the host waits for them
void nhflow_device::before_solve()
{
    if(qshare)
    {
    be->flush();
    return;
    }

    std::string err;
    be->sync(err);
    ++nsync;
}

void nhflow_device::vel_arrays(int *a, int UHo, int VHo, int WHo) const
{
    a[0]=offF[UHo]; a[1]=offF[VHo]; a[2]=offF[WHo]; a[3]=offF[NA_U]; a[4]=offF[NA_V]; a[5]=offF[NA_W];
    a[6]=offF[NA_WL]; a[7]=offB[NB_F4]; a[8]=offB[NB_WET]; a[9]=offB[NB_DEEP];
}

// a byte slice (the wet and deep flags) with the list of gcsl_start4Vint 50
void nhflow_device::ghostb(int b)
{
    if(gn[NG_WET]==0)
    return;

    nhf_host_par H = *H0;
    H.n = int(gn[NG_WET]);
    H.a[0] = int(offB[b]);
    H.a[1] = int(offI[NI_GL] + gl[NG_WET]);
    H.a[2] = int(offF[NA_GC] + gc[NG_WET]);
    run(NHK_ghostb,H);
}

// nhflow_fsf_f::wetdry (A 540 1) after the level of the stage: the new flags, the level of the columns that dry, the
// eta ghost cells, the isolated columns, the velocities, momenta of the input and omega of the dry columns, the faces
// of the dry columns with their momentum fluxes (wetdry_fluxes with the new flags), the deep flags
void nhflow_device::wetdry(int Eo, int UHi, int VHi, int WHi, int WLa, bool fluxes)
{
    nhf_host_par K = *H0;
    columns(K);
    int *a = K.a;

    a[0]=offF[Eo]; a[1]=offF[WLa]; a[2]=offF[NA_DEP]; a[3]=offB[NB_WET]; a[4]=offB[NB_WTMP];
    run(NHK_wd1,K);

    a[0]=offB[NB_WET]; a[1]=offB[NB_WTMP];
    run(NHK_wdcopy,K);

    ghost(NG_ETA,Eo);
    ghostb(NB_WET);

    a[0]=offB[NB_WET]; a[1]=offB[NB_WTMP]; a[2]=offB[NB_FS4];
    run(NHK_wd3,K);

    a[0]=offB[NB_WET]; a[1]=offB[NB_WTMP];
    run(NHK_wdcopy,K);

    ghostb(NB_WET);

    a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[UHi]; a[4]=offF[VHi]; a[5]=offF[WHi];
    a[6]=offF[NA_OMF]; a[7]=offB[NB_WET];
    run(NHK_wd5,K);

    // the semi-implicit step reads no HLL face states
    if(fluxes)
    {
    nhf_host_par X = *H0;
    cells(X,0,X.knox-X.ulast,0,X.knoy,0,1);
    int *b = X.a;
    b[0]=offF[Eo]; b[1]=offF[NA_WL]; b[2]=offF[NA_DEP]; b[3]=offF[NA_ETS]; b[4]=offF[NA_ETN]; b[5]=offF[NA_DS];
    b[6]=offF[NA_DN]; b[7]=offF[NA_DFXD]; b[8]=offF[NA_FXU]; b[9]=offF[NA_FXV]; b[10]=offF[NA_FXW];
    b[11]=offF[NA_SXL]; b[12]=offF[NA_SXR]; b[13]=offB[NB_WET]; b[14]=offB[NB_F1];
    run(NHK_wdfx,X);
    }

    if(fluxes && H0->jdir==1)
    {
    nhf_host_par Y = *H0;
    cells(Y,0,Y.knox,0,Y.knoy-Y.vlast,0,1);
    int *b = Y.a;
    b[0]=offF[Eo]; b[1]=offF[NA_WL]; b[2]=offF[NA_DEP]; b[3]=offF[NA_ETE]; b[4]=offF[NA_ETW]; b[5]=offF[NA_DE];
    b[6]=offF[NA_DW]; b[7]=offF[NA_DFYD]; b[8]=offF[NA_FYU]; b[9]=offF[NA_FYV]; b[10]=offF[NA_FYW];
    b[11]=offF[NA_SYL]; b[12]=offF[NA_SYR]; b[13]=offB[NB_WET]; b[14]=offB[NB_F2];
    run(NHK_wdfy,Y);
    }

    a[0]=offF[WLa]; a[1]=offB[NB_WET]; a[2]=offB[NB_DEEP]; a[3]=offF[NA_BED]; a[4]=offB[NB_FSN];
    a[6]=offF[NA_DXN]; a[7]=offF[NA_DYN];
    run(NHK_wd6,K);

    ghostb(NB_DEEP);
}

// the curvilinear grid (G 50): the ghost cells of the side walls as nhflow_curv::pair_bc forms them (the j-walls, not the
// open y edges; the i-walls of G 52 1; no B 60 on the device): the ghost cell, its source in the column, the face, its direction
bool nhflow_device::pair_list(lexer *p, std::string &err)
{
    pairs.clear();
    rivs.clear();

    if(p->geo_curv!=1)
    return true;

    auto C = [&](int a, int b, int c) { return (a-p->imin)*p->jmax*p->kmax + (b-p->jmin)*p->kmax + c-p->kmin; };
    auto S = [&](int a, int b) { return (a-p->imin)*p->jmax + (b-p->jmin); };

    // the river outflow (B 60, river_xp; a block with G 54 2 on the multi-block grid): first, as nhflow_curv::pair_bc
    if(p->B60>=1 && p->river_xp==1 && p->open_xp==0)
    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    for(int kk=0; kk<p->knoz; ++kk)
    if(p->flag4[C(ii,jj,kk)]>0 && p->flag4[C(ii+1,jj,kk)]<0)
    {
    rivs.push_back(C(ii,jj,kk));
    rivs.push_back(C(ii-1,jj,kk));
    rivs.push_back(S(ii,jj));
    rivs.push_back(0);
    }

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    for(int kk=0; kk<p->knoz; ++kk)
    if(p->flag4[C(ii,jj,kk)]>0)
    {
        if(p->flag4[C(ii,jj-1,kk)]<0 && (p->open_ym==0 || p->origin_j+jj>0))
        for(int q=0; q<3; ++q)
        {
        pairs.push_back(C(ii,jj-1-q,kk));
        pairs.push_back(C(ii,jj+q,kk));
        pairs.push_back(S(ii,jj-1));
        pairs.push_back(2);
        }

        if(p->flag4[C(ii,jj+1,kk)]<0 && (p->open_yp==0 || p->origin_j+jj<p->gknoy-1))
        for(int q=0; q<3; ++q)
        {
        pairs.push_back(C(ii,jj+1+q,kk));
        pairs.push_back(C(ii,jj-q,kk));
        pairs.push_back(S(ii,jj));
        pairs.push_back(2);
        }
    }

    // G 52 1 (multi-block grids): the i-walls as the j-walls (nhflow_curv::iwall: not the in- and outflow, the open edges,
    // the wave generation); the CPU mirrors them after the j-walls, a ghost cell of both takes the i-wall
    if(p->G52==1)
    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    for(int kk=0; kk<p->knoz; ++kk)
    if(p->flag4[C(ii,jj,kk)]>0)
    {
        if(p->flag4[C(ii-1,jj,kk)]<0 && nhflow_curv::iwall(p,0))
        for(int q=0; q<3; ++q)
        {
        pairs.push_back(C(ii-1-q,jj,kk));
        pairs.push_back(C(ii+q,jj,kk));
        pairs.push_back(S(ii-1,jj));
        pairs.push_back(1);
        }

        if(p->flag4[C(ii+1,jj,kk)]<0 && nhflow_curv::iwall(p,1))
        for(int q=0; q<3; ++q)
        {
        pairs.push_back(C(ii+1+q,jj,kk));
        pairs.push_back(C(ii-q,jj,kk));
        pairs.push_back(S(ii,jj));
        pairs.push_back(1);
        }
    }

    // the order of the CPU in passes of the kernel: a pair runs after the pairs before it that write its source or its ghost
    // cell, or read its ghost cell (a channel narrower than 3 cells: the walls mirror ghost cells of each other); mostly one
    const size_t ne = pairs.size()/4;
    std::vector<int> lw(size_t(p->imax)*p->jmax*p->kmax,-1), lr(lw.size(),-1), lev(ne,0);
    int nlev = 0;

    for(size_t e=0; e<ne; ++e)
    {
        const int g = pairs[4*e], a = pairs[4*e+1];
        const int l = std::max({lw[a]+1, lw[g]+1, lr[g]+1, 0});
        lev[e] = l;
        lw[g] = l;
        lr[a] = std::max(lr[a],l);
        nlev = std::max(nlev,l+1);
    }

    std::vector<int> sorted;
    sorted.reserve(pairs.size());
    pair_lev.assign(1,0);
    for(int l=0; l<nlev; ++l)
    {
        for(size_t e=0; e<ne; ++e)
        if(lev[e]==l)
        sorted.insert(sorted.end(),pairs.begin()+4*e,pairs.begin()+4*e+4);
        pair_lev.push_back(int(sorted.size()/4));
    }
    pairs.swap(sorted);

    return true;
}

// nhk_pair on the pair of arrays u, v (after their ghost cells)
void nhflow_device::pair(int u, int v)
{
    if(!rivs.empty())
    {
    nhf_host_par H = *H0;
    H.n = int(rivs.size()/4);
    H.a[0] = int(offI[NI_PAIR] + long(pairs.size()));
    H.a[1] = int(offF[u]);
    H.a[2] = int(offF[v]);
    H.a[3] = int(offF[NA_SGE]);
    H.r[0] = riv_uo;
    H.dt = riv_dt;
    run(NHK_rivout,H);
    }

    if(pairs.empty())
    return;

    // in the passes of pair_list (one unless the walls mirror ghost cells of each other)
    for(size_t l=0; l+1<pair_lev.size(); ++l)
    {
    nhf_host_par H = *H0;
    H.n = pair_lev[l+1]-pair_lev[l];
    H.a[0] = int(offI[NI_PAIR] + 4*long(pair_lev[l]));
    H.a[1] = int(offF[u]);
    H.a[2] = int(offF[v]);
    run(NHK_pair,H);
    }
}

// the pressure of the walls in the ghost faces of a flux array f (gwx, gwy): e eta, dd the depth of the faces
void nhflow_device::wallp(int f, int e, int dd, int first, int n)
{
    if(n==0)
    return;

    nhf_host_par H = *H0;
    H.n = n;
    H.a[0] = int(offF[f]);
    H.a[1] = int(offF[e]);
    H.a[2] = int(offF[dd]);
    H.a[3] = int(offI[NI_GW] + first);
    // the curvilinear grid: the other horizontal momentum flux of the face
    H.a[4] = int(offF[f==NA_FXU ? NA_FXV : NA_FYU]);
    H.a[5] = f==NA_FXU ? 0 : 1;
    run(NHK_wallp,H);
}

void nhflow_device::stage(lexer *p, int s)
{
    // the state of the input and of the output of stage s: 0 the state of the step, 1 and 2 the stage outputs
    const int in = s;
    const int out = (s==rk-1) ? 0 : s+1;

    const int UHi = NA_UH0+3*in, VHi = NA_VH0+3*in, WHi = NA_WH0+3*in;
    const int UHo = NA_UH0+3*out, VHo = NA_VH0+3*out, WHo = NA_WH0+3*out;
    const int Ei = NA_E0+in, Eo = NA_E0+out;

    double c0=0.0, c1=1.0;
    int form=0;

    if(rk==2 && s==1)
    {
    c0 = 0.5;
    c1 = 0.5;
    }

    if(rk==3 && s==1)
    {
    c0 = 0.75;
    c1 = 0.25;
    }

    if(rk==3 && s==2)
    {
    c0 = 1.0/3.0;
    c1 = 2.0/3.0;
    form = 1;
    }

    pstage = s;

    nhf_host_par H = *H0;
    H.dt = p->dt;
    H.c0 = c0;
    H.c1 = c1;
    H.cdt = (s==0) ? p->dt : c1*p->dt;
    H.form = form;
    H.alf = (rk==2) ? (s==0 ? 1.0 : 0.5) : (s==0 ? 1.0 : (s==1 ? 0.25 : 2.0/3.0));
    H.nlim = nh ? 1 : 2;
    H.w1 = p->W1;
    H.rw1 = 1.0/p->W1;


    // the projection and the implicit diffusion: the sigma metrics of the level of the stage input (phase_F,
    // nhflow_sigma::sigma_update)
    if(nh || dif)
    sigma(p,Ei);

    // the slopes of that level for the breaking model
    if(brks)
    brk_slope(p,Ei);

    // eta at the faces
    {
    nhf_host_par K = H;
    columns(K);
    int *a = K.a;
    a[0]=offF[Ei]; a[1]=offF[NA_DEP]; a[2]=offF[NA_ETS]; a[3]=offF[NA_ETN]; a[4]=offF[NA_ETE]; a[5]=offF[NA_ETW];
    a[6]=offF[NA_DS]; a[7]=offF[NA_DN]; a[8]=offF[NA_DE]; a[9]=offF[NA_DW]; a[10]=offF[NA_CX]; a[11]=offF[NA_CY];
    a[12]=offF[NA_DXP]; a[13]=offF[NA_DYP]; a[14]=offB[NB_WET]; a[15]=offB[NB_FS1]; a[16]=offB[NB_FS2];
    a[17]=offF[NA_WL]; a[18]=offF[NA_DFX]; a[19]=offF[NA_DFXD]; a[20]=offF[NA_DFY]; a[21]=offF[NA_DFYD];
    a[22]=offF[NA_DXN]; a[23]=offF[NA_DYN];
    run(NHK_etaface,K);
    }

    // the fluxes of the x- and y-faces
    {
    nhf_host_par K = H;
    cells(K,0,H.knox-H.ulast,0,H.knoy,0,H.knoz);
    int *a = K.a;
    a[0]=offF[NA_U]; a[1]=offF[UHi]; a[2]=offF[VHi]; a[3]=offF[WHi]; a[4]=offF[NA_DS]; a[5]=offF[NA_DN];
    a[6]=offF[NA_ETS]; a[7]=offF[NA_ETN]; a[8]=offF[NA_DFXD]; a[9]=offF[NA_CX];
    a[10]=offF[NA_FXE]; a[11]=offF[NA_FXU]; a[12]=offF[NA_FXV]; a[13]=offF[NA_FXW];
    a[14]= keep_speeds ? int(offF[NA_SXL]) : -1; a[18]=offF[NA_SXR];
    a[15]=offB[NB_F1]; a[16]=offB[NB_WET]; a[17]=offB[NB_DF]; a[19]=offF[NA_V];
    run(NHK_xface,K);
    }

    if(H.jdir==1)
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy-H.vlast,0,H.knoz);
    int *a = K.a;
    a[0]=offF[NA_V]; a[1]=offF[UHi]; a[2]=offF[VHi]; a[3]=offF[WHi]; a[4]=offF[NA_DE]; a[5]=offF[NA_DW];
    a[6]=offF[NA_ETE]; a[7]=offF[NA_ETW]; a[8]=offF[NA_DFYD]; a[9]=offF[NA_CY];
    a[10]=offF[NA_FYE]; a[11]=offF[NA_FYU]; a[12]=offF[NA_FYV]; a[13]=offF[NA_FYW];
    a[14]= keep_speeds ? int(offF[NA_SYL]) : -1; a[18]=offF[NA_SYR];
    a[15]=offB[NB_F2]; a[16]=offB[NB_WET]; a[17]=offB[NB_DF]; a[19]=offF[NA_U];
    run(NHK_yface,K);
    }

    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    int *a = K.a;
    a[0]=offF[NA_FXE]; a[1]=offF[NA_FYE]; a[2]=offB[NB_F4]; a[3]=offB[NB_WET];
    run(NHK_fzero,K);
    }

    {
    const int gg[2] = {NG_FXE,NG_FYE}, ga[2] = {NA_FXE,NA_FYE};
    ghosts(gg,ga,2);
    }

    // the continuity fluxes of the boundary faces of the open edges (ghostcell::start1V 14, start2V 14)
    if(!ofl.empty())
    oflux(0,Eo);

    // the level of the momenta UHi, VHi, WHi (nhflow_momentum_RK2::stage_WLi) for the implicit diffusion
    if(dif)
    {
    nhf_host_par K = H;
    cells(K,-1,H.knox+1,-1,H.knoy+1,0,1);     // with the ghost columns next to the grid
    K.nk = 1;
    K.a[0] = offF[NA_WL]; K.a[1] = offF[NA_WLI];
    run(NHK_efcopy,K);
    }

    // the level of the stage
    {
    nhf_host_par K = H;
    columns(K);
    int *a = K.a;
    a[0]=offF[NA_FXE]; a[1]=offF[NA_FYE]; a[2]=offF[NA_E0]; a[3]=offF[Ei]; a[4]=offF[Eo]; a[5]=offF[NA_WL];
    a[6]=offF[NA_DEP]; a[7]=offF[NA_DET]; a[8]=offF[NA_DXN]; a[9]=offF[NA_DYN]; a[10]=offF[NA_DZN];
    a[11]=offB[NB_F4]; a[12]=offB[NB_WET]; a[13]=offB[NB_FS4]; a[14]=offB[NB_DRY];
    a[15]= nz>0 ? int(offI[NI_ZIX]) : -1; a[16]=offB[NB_ZFL]; a[17]=offF[NA_ZRG]; a[18]=offF[NA_ZRB]; a[19]=offF[NA_ZET];
    a[20]=offB[NB_DEEP]; a[21]=offF[NA_ZBE];
    run(NHK_level,K);
    }

    if(!lci.empty())
    lateral_level(p,Eo);

    // the ghost level of the open edges (fsfinflow_nhflow before gcsl_start4)
    if(ne>0)
    edgewl(Eo);

    {
    const int gg[3] = {NG_ETA,NG_ETA,NG_DET}, ga[3] = {NA_WL,Eo,NA_DET};
    ghosts(gg,ga,3);
    }

    // wetting and drying (nhflow_fsf_f::wetdry at the end of rk2_step, rk3_step): the flags of the stage output
    wetdry(Eo,UHi,VHi,WHi);

    // the ghost faces of the momentum fluxes (aij_U, _V, _W of phase_M), of U and V at the walls with the pressure of
    // the level of the stage output, which the CPU step has in eta when it builds them
    {
    const int gg[6] = {NG_FXV,NG_FXW,NG_FYU,NG_FYW,NG_FXU,NG_FYV}, ga[6] = {NA_FXV,NA_FXW,NA_FYU,NA_FYW,NA_FXU,NA_FYV};
    ghosts(gg,ga,6);
    }
    wallp(NA_FXU,Eo,NA_DFXD,0,int(gwx.size()/3));
    wallp(NA_FYV,Eo,NA_DFYD,int(gwx.size()),int(gwy.size()/3));

    // the momentum fluxes of the boundary faces of the open edges (ghostcell::start1V, start2V 10, 11, 12)
    if(!ofl.empty())
    oflux(1,Eo);

    // omega
    {
    nhf_host_par K = H;
    columns(K);
    int *a = K.a;
    a[0]=offF[NA_OMF]; a[1]=offF[NA_FXE]; a[2]=offF[NA_FYE]; a[3]=offF[NA_DET];
    a[4]=offF[NA_DXN]; a[5]=offF[NA_DYN]; a[6]=offF[NA_DZN];
    a[7]=offB[NB_F4]; a[8]=offB[NB_F7]; a[9]=offB[NB_WET];
    a[10]=offI[NI_TOPK]; a[11]=offI[NI_BEDK];
    run(NHK_omega,K);
    }

    ghost(NG_OMF,NA_OMF);

    // wave breaking (phase_F after omega)
    if(brk)
    breaking(p,s,Eo);

    // the vertical fluxes of the momenta
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz-H.wlast);
    int *a = K.a;
    a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[NA_OMF]; a[4]=offF[NA_DZN]; a[5]=offF[NA_DZP];
    a[6]=offF[NA_FZU]; a[7]=offF[NA_FZV]; a[8]=offF[NA_FZW];
    a[9]=offB[NB_F3]; a[10]=offB[NB_F4]; a[11]=offB[NB_WET]; a[12]=offB[NB_DZ0]; a[13]=offF[NA_WL];
    run(NHK_fz,K);
    }

    {
    const int gg[3] = {NG_FZU,NG_FZV,NG_FZW}, ga[3] = {NA_FZU,NA_FZV,NA_FZW};
    ghosts(gg,ga,3);
    }

    // the momenta of the stage
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    int *a = K.a;
    a[0]=offF[NA_UH0]; a[1]=offF[NA_VH0]; a[2]=offF[NA_WH0]; a[3]=offF[UHi]; a[4]=offF[VHi]; a[5]=offF[WHi];
    a[6]=offF[UHo]; a[7]=offF[VHo]; a[8]=offF[WHo]; a[9]=offF[Eo]; a[10]=offF[NA_DFXD]; a[11]=offF[NA_DFYD];
    a[12]=offF[NA_FXU]; a[13]=offF[NA_FXV]; a[14]=offF[NA_FXW]; a[15]=offF[NA_FYU]; a[16]=offF[NA_FYV]; a[17]=offF[NA_FYW];
    a[18]=offF[NA_FZU]; a[19]=offF[NA_FZV]; a[20]=offF[NA_FZW]; a[21]=offF[NA_DXN]; a[22]=offF[NA_DYN]; a[23]=offF[NA_DZN];
    a[24]=offB[NB_F4]; a[25]=offB[NB_WET];
    a[26] = nh ? int(offF[NA_P]) : -1; a[27]=offF[NA_SGX]; a[28]=offF[NA_SGY]; a[29]=offF[NA_WL]; a[30]=offB[NB_DEEP];
    a[31]=offF[NA_DXP]; a[32]=offF[NA_DYP]; a[33]=offB[NB_FS4];
    a[34]=offF[NA_KS]; a[35]=offB[NB_WALL]; a[36]=offF[NA_U]; a[37]=offF[NA_V]; a[38]=offF[NA_W];
    a[39] = dif ? int(offF[NA_FU]) : -1; a[40]=offF[NA_FV]; a[41]=offF[NA_FW];
    // the turbulence model: T 33 1 (k), the extra stresses, d->WL of the CPU at this stage (the level of the step
    // before the last stage, then the stage output)
    a[42] = (tm>0 && p->T33==1) ? int(offF[NA_KIN]) : -1;
    a[43] = tqon ? int(offF[NA_TQ]) : -1;
    a[44] = tm>0 ? int(offF[s==rk-1 ? NA_WL : NA_WLN]) : 0;
    a[45]=offF[NA_DZP]; a[46]=offF[NA_SGZ]; a[47] = tm>0 ? int(offF[NA_TC]) : 0;
    a[48] = fcon ? int(offF[NA_FC]) : -1;
    // the forces of CORAL's nets: the first stage takes those of the step before
    {
    const int xs = s==0 ? 1-xset : xset;
    for(int m=0; m<3; ++m)
    a[60+m] = xnets ? int(offF[NA_XU0+3*xs+m]) : -1;
    }

    // ... with the velocities in the same pass (nhk_momv), unless the implicit diffusion comes in between
    if(fuse && !dif)
    {
    vel_arrays(a+50,UHo,VHo,WHo);
    run(NHK_momv,K);
    }
    else
    run(NHK_mom,K);
    }

    // the implicit momentum diffusion (A 512 2) and the update of the stage
    if(dif)
    diffuse(p,H,UHi,VHi,WHi,UHo,VHo,WHo);

    // the velocities
    if(!fuse || dif)
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    vel_arrays(K.a,UHo,VHo,WHo);
    run(NHK_vel,K);
    }

    // (the ghost cells of W before the pairs of U and V: other arrays)
    const int gvel[3] = {NG_U,NG_V,NG_W}, avel[3] = {NA_U,NA_V,NA_W};
    ghosts(gvel,avel,3);
    pair(NA_U,NA_V);

    // the projection (phase_P: velcalc, the projection, velcalc)
    if(nh)
    {
    // (with the velocities in the pass of the corrections: nhk_pvelv)
    project(p,UHo,VHo,WHo,H.alf);

    if(!fuse)
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    vel_arrays(K.a,UHo,VHo,WHo);
    run(NHK_vel,K);
    }

    ghosts(gvel,avel,3);
    pair(NA_U,NA_V);
    }

    // the relaxation zones on the stage output (phase_E: U_relax, V_relax, W_relax after the ghost cells of the
    // velocities, before those of the momenta)
    if(nz>0)
    {
    nhf_host_par K = H;
    K.i0 = K.j0 = K.k0 = 0;
    K.ni = int(nz);
    K.nj = 1;
    K.nk = H.knoz;
    int *a = K.a;
    a[0]=offI[NI_ZCI]; a[1]=offI[NI_ZCJ]; a[2]=offB[NB_ZFL]; a[3]=offF[NA_ZRG]; a[4]=offF[NA_ZRB]; a[5]=offF[NA_ZET];
    a[6]=offF[NA_TU]; a[7]=offF[NA_TV]; a[8]=offF[NA_TW]; a[9]=offF[NA_DEP];
    a[10]=offF[NA_U]; a[11]=offF[NA_V]; a[12]=offF[NA_W]; a[13]=offF[UHo]; a[14]=offF[VHo]; a[15]=offF[WHo];
    a[16]=offB[NB_F4]; a[17]=offB[NB_WET]; a[18]=offB[NB_DEEP];
    a[19] = nh ? int(offF[NA_P]) : -1; a[20]=offB[NB_F7]; a[21]=offF[NA_ZBE]; a[22]=offF[NA_ZBU];
    run(NHK_wrelax,K);
    }

    if(!lci.empty())
    {
    lateral_vel(p,UHo,VHo,WHo);
    ghosts(gvel,avel,3);
    pair(NA_U,NA_V);
    }

    {
    const int gg[3] = {NG_UH,NG_VH,NG_WH}, ga[3] = {UHo,VHo,WHo};
    ghosts(gg,ga,3);
    }
    pair(UHo,VHo);
}

// ---------------------------------------------------------------------------------------------------------------------
// the implicit momentum diffusion (A 512 2, nhflow_idiff): per component the system of nhk_dmat, solved on the device
// (REEFMG, single precision, for the increment over the stage input) or on the host with the solver of the CPU (N 60 3:
// bicgstab_ijk::startV from the stage input, as nhflow_idiff); then the update of the stage (nhk_mupd)
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::diffuse(lexer *p, const nhf_host_par &H, int UHi, int VHi, int WHi, int UHo, int VHo, int WHo)
{
    const int Xs[3] = {NA_XU,NA_XV,NA_XW};
    const int Fs[3] = {NA_FU,NA_FV,NA_FW};
    const int Is[3] = {UHi,VHi,WHi};
    const bool ondev = dfuse && rmg!=nullptr;

    for(int c=0; c<3; ++c)
    {
    // 2D: no v diffusion, VHDIFF holds the input (nhflow_idiff_2D::diff_v)
    if(c==1 && p->j_dir==0)
    continue;

    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    int *a = K.a;
    a[0]=offF[NA_VISC]; a[1]=offF[NA_EV]; a[2]=offF[UHi]; a[3]=offF[VHi]; a[4]=offF[WHi]; a[5]=offF[Fs[c]];
    a[6]=offF[NA_SGX]; a[7]=offF[NA_SGY]; a[8]=offF[NA_SGZ]; a[9]=offF[NA_SGXX];
    a[10]=offF[NA_DXP]; a[11]=offF[NA_DXN]; a[12]=offF[NA_DYP]; a[13]=offF[NA_DYN]; a[14]=offF[NA_DZP]; a[15]=offF[NA_DZN];
    a[16]=offF[NA_WLI]; a[17]=offF[NA_U]; a[18]=offF[NA_V]; a[19]=offF[NA_KS];
    a[20]=offB[NB_F4]; a[21]=offB[NB_DF]; a[22]=offB[NB_WET]; a[23]=c;
    a[24] = -1;
    a[40] = int(offF[offF[NA_EVH+1]>offF[NA_EVH] ? NA_EVH : NA_EV]);
    // the breaking viscosity (A 550)
    a[41] = brk ? int(offF[NA_VB]) : -1;
    K.ti[0] = p->A550;
    K.ti[1] = nhflow_vbsig(p) ? 1 : 0;
    K.r[0] = nhflow_vbv(p);

    if(ondev)
    {
    a[24] = int(rmgoff);
    a[25] = int(rmgaoff[RMG_P]/4);
    a[26] = int((rmgaoff[RMG_N]-rmgaoff[RMG_P])/4);
    a[27] = int(rmgaoff[RMG_F]/4);
    a[28] = int(rmgaoff[RMG_ACT]);
    a[29] = int(rmgsk); a[30] = int(rmgsi); a[31] = int(rmghh);
    }
    else
    {
    for(int m=0; m<7; ++m)
    a[32+m] = offF[NA_MP+m];
    a[39] = offF[NA_RHS];
    }

    run(NHK_dmat,K);

    if(ondev)
    {
    std::string err;
    before_solve();

    // the fine level alone (nuse 1): the system is close to the identity (dt nu over the square of the spacing small
    // but for thin cells, where the vertical coupling dominates), so BiCGStab preconditioned by dsweeps zebra
    // sweeps of vertical lines (exact in the vertical) converges in one or two iterations, without the hierarchy of
    // the projection (its coarsening at every solve was most of the cost)
    rmg->coarsen(1);
    rmgother = true;
    rmg->set_batch(dbatch);
    double rel = 1.0;
    // (with the breaking viscosity the diffusion is a main term of the surf zone: one order closer than the projection)
    const double dtol = brk ? 0.1*ptol : ptol;
    const int it = khost ? rmg->krylov(1,0,0,0,dsweeps,1,dtol,pmaxit,rel)
                         : rmg->krylov_gpu(1,0,0,0,dsweeps,1,dtol,pmaxit,rel);
    dbatch = rmg->batch();

    if(!rmg->sync(err))
    cout<<"NHFLOW device: the solve of the diffusion failed: "<<err<<endl;

    ++dsolves;
    diters += it;
    dworst = MAX(dworst,rel);

    nhf_host_par Q = H;
    cells(Q,0,H.knox,0,H.knoy,0,H.knoz);
    int *b = Q.a;
    b[0] = offF[Xs[c]]; b[1] = offF[Is[c]];
    b[10] = int(rmgoff); b[11] = int(rmgaoff[RMG_U]/4); b[19] = int(rmgaoff[RMG_ACT]);
    b[20] = int(rmgsk); b[21] = int(rmgsi); b[22] = int(rmghh);
    run(NHK_dback,Q);
    }
    else
    {
    std::string err;
    be->sync(err);
    ++nsync;

    fdm_nhf *d = pd;
    int i,j,k,n;
    std::vector<std::vector<double> > m(8);

    for(int e=0; e<8; ++e)
    {
    m[e].resize(N);
    if(bits==64) get<double>(e<7 ? NA_MP+e : NA_RHS,m[e].data(),N); else get<float>(e<7 ? NA_MP+e : NA_RHS,m[e].data(),N);
    }

    std::vector<double> x(N);
    if(bits==64) get<double>(Is[c],x.data(),N); else get<float>(Is[c],x.data(),N);

    n=0;
    LOOP
    {
    d->M.p[n] = m[0][IJK];
    d->M.n[n] = m[1][IJK];
    d->M.s[n] = m[2][IJK];
    d->M.w[n] = m[3][IJK];
    d->M.e[n] = m[4][IJK];
    d->M.t[n] = m[5][IJK];
    d->M.b[n] = m[6][IJK];
    d->rhsvec.V[n] = m[7][IJK];
    ++n;
    }

    dsolv->startV(p,hpgc,x.data(),d->rhsvec,d->M,4);

    if(bits==64) put<double>(Xs[c],x.data(),N); else put<float>(Xs[c],x.data(),N);
    }
    }

    // the update of the stage
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    int *a = K.a;
    a[0]=offF[NA_UH0]; a[1]=offF[NA_VH0]; a[2]=offF[NA_WH0];
    a[3]=offF[NA_XU]; a[4]=offF[p->j_dir==0 ? VHi : NA_XV]; a[5]=offF[NA_XW];
    a[6]=offF[UHo]; a[7]=offF[VHo]; a[8]=offF[WHo];
    a[9]=offF[NA_FU]; a[10]=offF[NA_FV]; a[11]=offF[NA_FW];
    a[12]=offB[NB_F4];
    run(NHK_mupd,K);
}

// ---------------------------------------------------------------------------------------------------------------------
// the turbulence model (A 560 1, 21, 2, 22): the step of nhflow_kepsilon_IM1 / nhflow_komega_IM1::start at the start of
// the time step, with the velocities, omega and the level of the state; the sigma metrics of the level of the state (the
// CPU's sigma_update at the end of the step before, nhflow_momentum_RK2/RK3::start)
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::turbulence(lexer *p)
{
    sigma(p,NA_E0);

    nhf_host_par H = *H0;
    H.dt = p->dt;
    int *a;

    // the level of the state: d->WL of the CPU in the stages before the last
    {
    nhf_host_par K = H;
    columns(K);
    K.nk = 1;
    K.a[0] = offF[NA_WL]; K.a[1] = offF[NA_WLN];
    run(NHK_efcopy,K);
    }

    // the wall-function cells and the production of k (part 0: Pk_update, Pk_b_update, wallf_update)
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    a = K.a;
    a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[NA_EV]; a[4]=offF[NA_EV0]; a[5]=offF[NA_PK]; a[6]=offF[NA_PK0];
    a[7] = offF[NA_PKB+1]>offF[NA_PKB] ? int(offF[NA_PKB]) : -1;
    a[8]=offF[NA_SGX]; a[9]=offF[NA_SGY]; a[10]=offF[NA_SGZ]; a[11]=offF[NA_DXP]; a[12]=offF[NA_DYP]; a[13]=offF[NA_DZP];
    a[14]=offF[NA_DZN]; a[15]=offF[NA_WL]; a[16]=offF[NA_KS]; a[17]=offF[NA_TC]; a[18]=offF[NA_DXN]; a[19]=offF[NA_DYN];
    a[20]=offF[NA_BED]; a[21]=offF[NA_TWD]; a[22]=offF[NA_TWK]; a[23]=offF[NA_TWU];
    a[24]=offB[NB_F4]; a[25]=offB[NB_DF]; a[26]=offB[NB_WALL]; a[27]=offB[NB_TSOL]; a[28]=offB[NB_FS4]; a[29]=offB[NB_WET];
    a[30]=offB[NB_WALLF]; a[31]=offB[NB_TFLAG]; a[32]=offB[NB_WETN];
    a[33] = (brk && p->A543>0.0 && p->A561!=1) ? int(offF[NA_VB]) : -1;
    K.ti[0] = p->A550;
    K.r[0] = p->A543;
    run(NHK_tpk,K);
    }

    // newly wetted columns (wetting_ini)
    {
    nhf_host_par K = H;
    K.n = 1;
    a = K.a;
    a[0]=offF[NA_KIN]; a[1]=offF[NA_EPS]; a[2]=offF[NA_KN]; a[3]=offF[NA_EN];
    a[4]=offB[NB_WETN]; a[5]=offB[NB_WET]; a[6]=offB[NB_FS4]; a[7]=offB[NB_F4]; a[8]=offB[NB_DF]; a[9]=offB[NB_TFLAG];
    run(NHK_twet,K);
    }

    // k, then epsilon / omega
    for(int c=0; c<2; ++c)
    {
    tsolve(p,H,c);

    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    a = K.a;
    a[0]=offF[NA_TX]; a[1]=offF[NA_KIN]; a[2]=offF[NA_EPS]; a[3]=offF[NA_WL]; a[4]=offF[NA_ZP];
    a[5] = offF[NA_WDS+1]>offF[NA_WDS] ? int(offF[NA_WDS]) : -1;
    a[6]=offF[NA_TC]; a[7]=c;
    a[8]=offB[NB_F4]; a[9]=offB[NB_DF]; a[10]=offB[NB_WET]; a[11]=offB[NB_FS4]; a[12]=offB[NB_WETN];
    run(NHK_tpost,K);

    if(c==0)
    ghost(NG_KIN,NA_KIN);
    else
    ghost(NG_EPS,NA_EPS);
    }

    // the eddy viscosity
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    a = K.a;
    a[0]=offF[NA_KIN]; a[1]=offF[NA_EPS]; a[2]=offF[NA_U]; a[3]=offF[NA_V]; a[4]=offF[NA_W]; a[5]=offF[NA_VISC];
    a[6]=offF[NA_EV]; a[7]=offF[NA_EV0]; a[8]=offF[NA_SGX]; a[9]=offF[NA_SGY]; a[10]=offF[NA_SGZ]; a[11]=offF[NA_DXP];
    a[12]=offF[NA_DYP]; a[13]=offF[NA_DZP]; a[14]=offF[NA_DXN]; a[15]=offF[NA_DYN]; a[16]=offF[NA_DZN]; a[17]=offF[NA_WL];
    a[18]=offF[NA_BED]; a[19]=offF[NA_ZP]; a[20]=offF[NA_ZN]; a[21]=offF[NA_KS]; a[22]=offF[NA_SOL];
    a[23] = offF[NA_WDH+1]>offF[NA_WDH] ? int(offF[NA_WDH]) : -1;
    a[24]=offF[NA_TWD]; a[25] = tqon ? int(offF[NA_TQ]) : 0; a[26]=offF[NA_TC]; a[27]=int(N);
    a[28]=offB[NB_F4]; a[29]=offB[NB_DF]; a[30]=offB[NB_WET]; a[31]=offB[NB_WALLF];
    run(NHK_tev,K);
    }

    // the extra stresses of EARSM (earsm_update: their ghost cells)
    if(tqon && p->A559>0)
    for(int m=0; m<6; ++m)
    ghost(NG_EVT,NA_TQ,false,long(m)*N);

    // the relaxation zones, the values of the time level
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    a = K.a;
    a[0] = offF[NA_TRX+1]>offF[NA_TRX] ? int(offF[NA_TRX]) : -1;
    a[1]=offF[NA_KIN]; a[2]=offF[NA_EPS]; a[3]=offF[NA_EV]; a[4]=offF[NA_EV0]; a[5]=offF[NA_KN]; a[6]=offF[NA_EN];
    a[7] = tm==1 ? 1 : 0;
    a[8]=offB[NB_F4];
    run(NHK_trelax,K);
    }

    ghost(NG_KIN,NA_KIN);
    ghost(NG_EVT,NA_EV);
    ghost(NG_EVT,NA_EV0);

    if(tm==1)
    ghost(NG_EPS,NA_EPS);

    // the HLES split (A 561)
    if(offF[NA_EVH+1]>offF[NA_EVH])
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    a = K.a;
    a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_EV]; a[3]=offF[NA_EVH]; a[4]=offF[NA_SGX]; a[5]=offF[NA_SGY];
    a[6]=offF[NA_SGZ]; a[7]=offF[NA_DXP]; a[8]=offF[NA_DYP]; a[9]=offF[NA_DZP]; a[10]=offF[NA_DZN]; a[11]=offF[NA_WL];
    a[12]=offF[NA_KS]; a[13]=offF[NA_DXN]; a[14]=offF[NA_DYN]; a[15]=offF[NA_TC];
    a[16]=offB[NB_F4]; a[17]=offB[NB_DF]; a[18]=offB[NB_WET];
    run(NHK_thles,K);
    ghost(NG_EVT,NA_EVH);
    }

    // QCR (A 563)
    if(p->A563>0.0 && tqon)
    {
    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    a = K.a;
    a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[NA_EV]; a[4]=offF[NA_TQ]; a[5]=offF[NA_SGX];
    a[6]=offF[NA_SGY]; a[7]=offF[NA_SGZ]; a[8]=offF[NA_DXP]; a[9]=offF[NA_DYP]; a[10]=offF[NA_DZP]; a[11]=offF[NA_DZN];
    a[12]=offF[NA_WL]; a[13]=offF[NA_KS]; a[14]=offF[NA_TC]; a[15]=int(N);
    a[16]=offB[NB_F4]; a[17]=offB[NB_DF]; a[18]=offB[NB_WET];
    run(NHK_tqcr,K);

    for(int m=0; m<6; ++m)
    ghost(NG_EVT,NA_TQ,false,long(m)*N);
    }
}

// the system of k (c 0) or epsilon / omega (c 1): the rows (nhk_tmat), the solve on the device (REEFMG, the fine level as
// the diffusion of the momenta, for the increment over X0) or on the host with the solver of the CPU (N 60 3: startV from
// X0, as nhflow_k*_IM1), the solution in NA_TX
void nhflow_device::tsolve(lexer *p, const nhf_host_par &H, int c)
{
    const bool ondev = dfuse && rmg!=nullptr;

    nhf_host_par K = H;
    cells(K,0,H.knox,0,H.knoy,0,H.knoz);
    int *a = K.a;
    a[0]=offF[NA_KIN]; a[1]=offF[NA_EPS]; a[2]=offF[c==0 ? NA_KN : NA_EN]; a[3]=offF[NA_U]; a[4]=offF[NA_V]; a[5]=offF[NA_OMF];
    a[6]=offF[NA_EV0]; a[7]=offF[NA_VISC]; a[8]=offF[NA_PK]; a[9]=offF[NA_PK0];
    a[10] = offF[NA_PKB+1]>offF[NA_PKB] ? int(offF[NA_PKB]) : -1;
    a[11]=offF[NA_SGX]; a[12]=offF[NA_SGY]; a[13]=offF[NA_SGZ]; a[14]=offF[NA_SGXX]; a[15]=offF[NA_DXP]; a[16]=offF[NA_DXN];
    a[17]=offF[NA_DYP]; a[18]=offF[NA_DYN]; a[19]=offF[NA_DZP]; a[20]=offF[NA_DZN]; a[21]=offF[NA_WL]; a[22]=offF[NA_TWD];
    a[23]=offF[NA_TWK];
    a[24] = -1;

    if(ondev)
    {
    a[24] = int(rmgoff);
    a[25] = int(rmgaoff[RMG_P]/4);
    a[26] = int((rmgaoff[RMG_N]-rmgaoff[RMG_P])/4);
    a[27] = int(rmgaoff[RMG_F]/4);
    a[28] = int(rmgaoff[RMG_ACT]);
    a[29] = int(rmgsk); a[30] = int(rmgsi); a[31] = int(rmghh);
    }
    else
    {
    for(int m=0; m<7; ++m)
    a[32+m] = offF[NA_MP+m];
    a[39] = offF[NA_RHS];
    }

    a[40]=offF[NA_TX0]; a[41]=c; a[42]=offB[NB_F4]; a[43]=offB[NB_DF]; a[44]=offB[NB_WET]; a[45]=offB[NB_WALLF];
    a[46]=offF[NA_TC]; a[47]=offF[NA_TWU];
    K.ti[1] = (p->periodic2>0 && p->j_dir==1) ? 1 : 0;       // periodic sides in y: no cut-off there
    run(NHK_tmat,K);

    std::string err;

    if(ondev)
    before_solve();
    else
    {
    be->sync(err);
    ++nsync;
    }

    if(ondev)
    {
    rmg->coarsen(1);
    rmgother = true;
    rmg->set_batch(tbatch);
    double rel = 1.0;
    const int it = khost ? rmg->krylov(1,0,0,0,dsweeps,1,ttol,pmaxit,rel)
                         : rmg->krylov_gpu(1,0,0,0,dsweeps,1,ttol,pmaxit,rel);
    tbatch = rmg->batch();

    if(!rmg->sync(err))
    cout<<"NHFLOW device: the solve of the turbulence model failed: "<<err<<endl;

    ++tsolves;
    titers += it;
    tworst = MAX(tworst,rel);

    nhf_host_par Q = H;
    cells(Q,0,H.knox,0,H.knoy,0,H.knoz);
    int *b = Q.a;
    b[0] = offF[NA_TX]; b[1] = offF[NA_TX0];
    b[10] = int(rmgoff); b[11] = int(rmgaoff[RMG_U]/4); b[19] = int(rmgaoff[RMG_ACT]);
    b[20] = int(rmgsk); b[21] = int(rmgsi); b[22] = int(rmghh);
    run(NHK_dback,Q);
    return;
    }

    fdm_nhf *d = pd;
    int i,j,k,n;
    std::vector<std::vector<double> > m(8);

    for(int e=0; e<8; ++e)
    {
    m[e].resize(N);
    if(bits==64) get<double>(e<7 ? NA_MP+e : NA_RHS,m[e].data(),N); else get<float>(e<7 ? NA_MP+e : NA_RHS,m[e].data(),N);
    }

    std::vector<double> x(N);
    if(bits==64) get<double>(NA_TX0,x.data(),N); else get<float>(NA_TX0,x.data(),N);

    n=0;
    LOOP
    {
    d->M.p[n] = m[0][IJK];
    d->M.n[n] = m[1][IJK];
    d->M.s[n] = m[2][IJK];
    d->M.w[n] = m[3][IJK];
    d->M.e[n] = m[4][IJK];
    d->M.t[n] = m[5][IJK];
    d->M.b[n] = m[6][IJK];
    d->rhsvec.V[n] = m[7][IJK];
    ++n;
    }

    dsolv->startV(p,hpgc,x.data(),d->rhsvec,d->M,4);

    if(bits==64) put<double>(NA_TX,x.data(),N); else put<float>(NA_TX,x.data(),N);
}

// ---------------------------------------------------------------------------------------------------------------------
// the projection (A 520 2)
// ---------------------------------------------------------------------------------------------------------------------

// sigx, sigy, sigz, sigxx of the level of the stage input (nhflow_sigma::sigma_update with A 524 2): the filtered
// level (nhflow_filter::filter_sg: five passes, the ghost cells after each), then the metrics of every column
void nhflow_device::sigma(lexer *p, int Ei)
{
    nhf_host_par K = *H0;
    columns(K);
    K.nk = 1;
    int *a = K.a;

    a[0]=offF[Ei]; a[1]=offF[NA_EF];
    run(NHK_efcopy,K);
    ghost(NG_DET,NA_EF);

    for(int it=0; it<5; ++it)
    {
    a[0]=offF[NA_EF]; a[1]=offF[NA_EFB]; a[2]=offF[NA_FK]; a[3]=offB[NB_FS4]; a[4]=sgh; a[5]=gcsl_yskip(p) ? 0 : 1;
    run(NHK_sgf,K);
    a[0]=offF[NA_EFB]; a[1]=offF[NA_EF]; a[2]=offB[NB_FS4];
    run(NHK_sgw,K);
    ghost(NG_DET,NA_EF);
    }

    a[0]=offF[Ei]; a[1]=offF[NA_EF]; a[2]=offF[NA_BX]; a[3]=offF[NA_BY]; a[4]=offF[NA_BXX]; a[5]=offF[NA_BYY];
    a[6]=offF[NA_WL]; a[7]=offF[NA_SIG]; a[8]=offF[NA_SGX]; a[9]=offF[NA_SGY]; a[10]=offF[NA_SGXX]; a[12]=offF[NA_SGZ];
    a[13]=offF[NA_DXP]; a[14]=offF[NA_DYP]; a[15]=offF[NA_DXN]; a[16]=offF[NA_DYN];
    a[17]=offB[NB_WET]; a[18]=offB[NB_F7]; a[19]=offB[NB_SXOK];
    a[20] = (p->periodic2>0 && p->j_dir==1) ? 1 : 0;
    run(NHK_sigma,K);
}

// the projection of a stage (nhflow_pjm_corr::start): the right-hand side from the velocities of the stage output, the
// matrix (nhflow_poisson_pcorr), the solve, P += PCORR, the ghost cells of both, the corrections of the momenta
void nhflow_device::project(lexer *p, int UHo, int VHo, int WHo, double alpha)
{
    nhf_host_par K = *H0;
    K.dt = p->dt;
    K.alf = alpha;
    K.w1 = p->W1;
    K.rw1 = 1.0/p->W1;
    K.xsl = (nhflow_xwall_slip(p,1) ? 1 : 0) | (nhflow_xwall_slip(p,4) ? 2 : 0);
    int *a = K.a;

    cells(K,0,K.knox,0,K.knoy,0,K.knoz);
    a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[NA_SGX]; a[4]=offF[NA_SGY]; a[5]=offF[NA_SGZ];
    a[6]=offF[NA_DXP]; a[7]=offF[NA_DYP]; a[8]=offF[NA_DZN]; a[9]=offF[NA_DZP]; a[10]=offF[NA_RHS];
    a[11]=offB[NB_F4]; a[12]=offB[NB_WET]; a[13]=offB[NB_DEEP]; a[14]=offB[NB_FS4];
    run(NHK_prhs,K);

    a[0]=offF[NA_SGX]; a[1]=offF[NA_SGY]; a[2]=offF[NA_SGZ]; a[3]=offF[NA_SGXX]; a[4]=offF[NA_DXP]; a[5]=offF[NA_DXN];
    a[6]=offF[NA_DYP]; a[7]=offF[NA_DYN]; a[8]=offF[NA_DZP]; a[9]=offF[NA_DZN];
    for(int m=0; m<7; ++m)
    a[10+m] = offF[NA_MP+m];
    a[17]=offF[NA_RHS]; a[18]=offF[NA_P];
    a[19]=offB[NB_F4]; a[20]=offB[NB_F7]; a[21]=offB[NB_WET]; a[22]=offB[NB_DEEP]; a[23]=offB[NB_IO];
    a[24] = -1;
    if(rmgfuse)
    {
    a[24] = int(rmgoff);
    a[25] = int(rmgaoff[RMG_P]/4);
    a[26] = int((rmgaoff[RMG_N]-rmgaoff[RMG_P])/4);
    a[27] = int(rmgaoff[RMG_F]/4);
    a[28] = int(rmgaoff[RMG_ACT]);
    a[29] = int(rmgsk); a[30] = int(rmgsi); a[31] = int(rmghh);
    }
    a[32]=offB[NB_FS4];
    run(NHK_pmat,K);

    if(rmg!=nullptr)
    device_solve(p);
    else
    host_solve(p);

    // P += PCORR (the device solve has done it with the copy of the solution: nhk_rmgbadd)
    if(rmg==nullptr || !fuse)
    {
    cells(K,0,K.knox,0,K.knoy,0,K.knoz+1);
    a[0]=offF[NA_P]; a[1]=offF[NA_PC]; a[2]=offB[NB_F7]; a[3]=offB[NB_WET]; a[4]=offB[NB_DEEP];
    run(NHK_padd,K);
    }

    {
    const int gg[2] = {NG_P,NG_P}, ga[2] = {NA_P,NA_PC};
    ghosts(gg,ga,2);
    }

    cells(K,0,K.knox,0,K.knoy,0,K.knoz);
    a[0]=offF[NA_PC]; a[1]=offF[NA_SGX]; a[2]=offF[NA_SGY]; a[3]=offF[NA_DXP]; a[4]=offF[NA_DYP]; a[5]=offF[NA_DZN];
    a[6]=offF[NA_WL]; a[7]=offF[UHo]; a[8]=offF[VHo]; a[9]=offF[WHo];
    a[10]=offB[NB_F4]; a[11]=offB[NB_WET]; a[12]=offB[NB_DEEP]; a[13]=offB[NB_FS4];

    // ... and the velocities of the corrected momenta in the same pass (the second velcalc of phase_P; nlim as in stage)
    if(fuse)
    {
    K.nlim = 1;
    vel_arrays(a+20,UHo,VHo,WHo);
    run(NHK_pvelv,K);
    }
    else
    run(NHK_pvel,K);
}

// the solve on the device: the rows into level 0 of the REEFMG hierarchy, its coarse levels and factorisations,
// BiCGStab in single precision preconditioned by one V(2,2) cycle (reefmg_device::krylov, the scalars on the host),
// the solution back into the correction
void nhflow_device::device_solve(lexer *p)
{
    nhf_host_par K = *H0;
    cells(K,0,K.knox,0,K.knoy,0,K.knoz);
    int *a = K.a;

    for(int m=0; m<7; ++m)
    a[m] = offF[NA_MP+m];
    a[7] = offF[NA_RHS];
    a[10] = int(rmgoff);
    for(int m=0; m<7; ++m)
    a[11+m] = int(rmgaoff[RMG_P+m]/4);
    a[18] = int(rmgaoff[RMG_F]/4);
    a[19] = int(rmgaoff[RMG_ACT]);
    a[20] = int(rmgsk); a[21] = int(rmgsi); a[22] = int(rmghh);
    a[23] = offB[NB_F7]; a[24] = offB[NB_WET];
    if(!rmgfuse)
    run(NHK_rmgrows,K);

    std::string err;
    before_solve();

    if(pstage==0 && plagwait>0)
    --plagwait;

    const bool lag = plag && !anydry && pstage>0 && !rmgother && plagwait==0;

    if(!lag)
    {
    rmg->coarsen(rmglev);
    rmgother = false;
    }
    rmg->set_batch(pbatch);
    double rel = 1.0;
    int it = khost ? rmg->krylov(rmglev,2,2,0,16,1,ptol,pmaxit,rel)
                   : rmg->krylov_gpu(rmglev,2,2,0,16,1,ptol,pmaxit,rel);

    // the hierarchy of the first stage did not do: a new one, the solve again
    if(lag && !(rel<=ptol))
    {
    rmg->coarsen(rmglev);
    it += khost ? rmg->krylov(rmglev,2,2,0,16,1,ptol,pmaxit,rel)
                : rmg->krylov_gpu(rmglev,2,2,0,16,1,ptol,pmaxit,rel);
    ++plagre;
    }

    // a solve that ends above its start (diverged, or not a number) is not a correction: again on the fine level alone
    // (vertical lines, no coarse levels)
    if(!(rel<=1.0))
    {
    ++pdiv;
    if(pdiv==1)
    cout<<"!!! NHFLOW device: a pressure solve diverged (step "<<p->count<<", the residual "<<rel<<" of its start), solved again without coarse levels !!!"<<endl;

    it += rmg->krylov_gpu(1,0,0,0,16,1,ptol,pmaxit,rel);
    if(!(rel<=1.0) && pdiv==1)
    cout<<"!!! NHFLOW device: this solve diverged as well (the residual "<<rel<<" of its start) !!!"<<endl;
    }

    if(pstage==0)
    plagit = it;

    if(lag && it>plagit+1)
    plagwait = 20;

    pbatch = rmg->batch();

    if(!rmg->sync(err))
    cout<<"NHFLOW device: the solve failed: "<<err<<endl;

    ++psolves;
    piters += it;
    pworst = MAX(pworst,rel);

    a[0] = offF[NA_PC];
    a[11] = int(rmgaoff[RMG_U]/4);

    if(fuse)
    {
    a[1]=offF[NA_P]; a[2]=offB[NB_F7]; a[3]=offB[NB_WET]; a[4]=offB[NB_DEEP];
    run(NHK_rmgbadd,K);
    }
    else
    run(NHK_rmgback,K);
}

std::string nhflow_device::solve_info() const
{
    std::string dline;
    if(dsolves>0)
    {
        std::ostringstream o;
        o<<"the diffusion solved on "<<rmg->name()<<": the fine level, "<<dsweeps<<" zebra sweeps of vertical lines, BiCGStab in single precision to "
         <<(brk ? 0.1*ptol : ptol)<<", "<<setprecision(3)<<double(diters)/double(dsolves)<<" iterations per solve, the worst "<<dworst<<", "<<dsolves<<" solves";
        dline = o.str();
    }

    if(tsolves>0)
    {
        std::ostringstream o;
        o<<"the turbulence model solved on "<<rmg->name()<<": the fine level, "<<dsweeps<<" zebra sweeps of vertical lines, BiCGStab in single precision to "
         <<ttol<<", "<<setprecision(3)<<double(titers)/double(tsolves)<<" iterations per solve, the worst "<<tworst<<", "<<tsolves<<" solves";
        dline = dline.empty() ? o.str() : dline+"\nNHFLOW device: "+o.str();
    }

    if(!nh)
    return dline;

    if(!dline.empty())
    dline = "\nNHFLOW device: "+dline;

    if(rmg==nullptr)
    return rmgmsg.empty() ? "the projection solved on the host (the solver of the CPU)" : rmgmsg;

    std::ostringstream o;
    o<<"the projection solved on "<<rmg->name()<<": "<<rmglev<<" levels, BiCGStab in single precision to "<<ptol
     <<", "<<setprecision(3)<<(psolves>0 ? double(piters)/double(psolves) : 0.0)<<" iterations per solve, the worst "
     <<pworst<<", "<<psolves<<" solves"<<(pdiv>0 ? ", "+std::to_string(pdiv)+" diverged and solved again without coarse levels" : "")<<", GPU busy "<<rmg->gpu_time()<<" s, "
     <<(khost ? std::string("the scalars on the host (REEF3D_NHFLOW_DEVICE_HOSTKRYLOV)")
              : "the scalars and the stop on the device, "+std::to_string(rmg->krylov_polls())+" waits")
     <<(qshare ? ", one queue with the step" : "")
     <<(plag ? ", the hierarchy once per step while all columns are wet ("+std::to_string(plagre)+" solves again)" : "");
    return o.str()+dline;
}

// the solve of the pressure correction on the host with the solver of the CPU (psolv->startF as nhflow_pjm_corr): the
// rows of the device in the order of LOOP into d->M and d->rhsvec, the correction from 0, back to the device
void nhflow_device::host_solve(lexer *p)
{
    std::string err;
    be->sync(err);
    ++nsync;

    fdm_nhf *d = pd;
    int i,j,k,n;
    std::vector<double> v(NF);
    std::vector<std::vector<double> > m(8);

    for(int c=0; c<7; ++c)
    {
    m[c].resize(NF);
    if(bits==64) get<double>(NA_MP+c,m[c].data(),NF); else get<float>(NA_MP+c,m[c].data(),NF);
    }
    m[7].resize(NF);
    if(bits==64) get<double>(NA_RHS,m[7].data(),NF); else get<float>(NA_RHS,m[7].data(),NF);

    n=0;
    FBASELOOP
    {
    d->M.p[n] = 1.0;
    d->M.n[n] = d->M.s[n] = d->M.w[n] = d->M.e[n] = d->M.t[n] = d->M.b[n] = 0.0;
    d->rhsvec.V[n] = 0.0;
    ++n;
    }

    n=0;
    LOOP
    {
    const long f = FIJK;
    d->M.p[n] = m[0][f];
    d->M.n[n] = m[1][f];
    d->M.s[n] = m[2][f];
    d->M.w[n] = m[3][f];
    d->M.e[n] = m[4][f];
    d->M.t[n] = m[5][f];
    d->M.b[n] = m[6][f];
    d->rhsvec.V[n] = m[7][f];
    ++n;
    }

    std::fill(hpc.begin(),hpc.end(),0.0);

    // REEF3D_NHFLOW_DEVICE_CHECK: the rows of the last solve, for check()
    if(chk_rows)
    {
    hrows.assign(8*size_t(n),0.0);
    for(long r=0; r<n; ++r)
    {
    hrows[8*r+0]=d->M.p[r]; hrows[8*r+1]=d->M.n[r]; hrows[8*r+2]=d->M.s[r]; hrows[8*r+3]=d->M.w[r];
    hrows[8*r+4]=d->M.e[r]; hrows[8*r+5]=d->M.t[r]; hrows[8*r+6]=d->M.b[r]; hrows[8*r+7]=d->rhsvec.V[r];
    }
    }

    hsolv->startF(p,hpgc,hpc.data(),d->rhsvec,d->M,8);

    if(bits==64) put<double>(NA_PC,hpc.data(),NF); else put<float>(NA_PC,hpc.data(),NF);
}

// the targets of the generation zone at the start of the step (iowave::nhflow_precalc_relax at simtime, the levels of
// the state of the start of the step)
// ---------------------------------------------------------------------------------------------------------------------
// the relaxation zones: k x of the zone columns and the constants of the wave (nhk_wtarget); every step with B 530 (the
// wave on the background, iowave::nhflow_wave_background: k, the depth and the amplitudes of the step)
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::wave_consts(const nhflow_device_waves &zw)
{
    std::vector<double> c(32,0.0);
    c[0] = zw.k;
    c[1] = zw.wD;
    c[2] = zw.phimean;
    c[3] = zw.cosg;
    c[4] = zw.sing;
    c[5] = acos(-1.0);
    c[6] = 2.0*acos(-1.0);
    c[7] = zw.nh;
    for(int m=0; m<5; ++m)
    {
    c[8+m]  = zw.E[m];
    c[13+m] = zw.A[m];
    c[18+m] = 1.0/(1.0 + exp(-2.0*double(m+1)*zw.k*zw.depth));
    }
    c[23] = zw.depth;
    c[24] = zw.irr;
    c[25] = zw.M;
    c[26] = zw.mu;
    c[27] = zw.mv;

    if(bits==64)
    {
    put<double>(NA_ZPH,zw.kx.data(),nz);
    put<double>(NA_WVC,c.data(),32);
    }
    else
    {
    put<float>(NA_ZPH,zw.kx.data(),nz);
    put<float>(NA_WVC,c.data(),32);
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// tides and currents (B 510-514, B 520-525, B 530; nhflow_device_kernels_edge.h)
// ---------------------------------------------------------------------------------------------------------------------

// every step, after iowave::nhflow_bg_update (wavegen_precalc_nhflow): the wave of the zones on the background (B 530),
// the background of the zone columns and of the faces of the open edges at simtime
void nhflow_device::background(lexer *p)
{
    if(pflow==nullptr)
    return;

    if(p->B530>0 && nz>0)
    {
        nhflow_device_waves zw;

        if(pflow->nhflow_device_zones(p,&zw).empty() && long(zw.ci.size())==nz)
        wave_consts(zw);
    }

    if(!zbg && ne==0)
    return;

    pflow->nhflow_device_bg(p,pd,&wv);

    const long kz = p->knoz;

    auto put1 = [&](int a, const double *x, long nx)
    {
        if(nx<=0)
        return;
        if(bits==64) put<double>(a,x,nx); else put<float>(a,x,nx);
    };

    put1(NA_ZBE,wv.zbe.data(),2*nz);
    put1(NA_ZBU,wv.zbu.data(),4*nz*kz);
    put1(NA_EBG,wv.ebg.data(),3*ne);
    put1(NA_EBF,wv.ebf.data(),ne*kz);

    if(ne>0)
    put1(NA_EDQ,wv.eqr,5);
}

// iowave::nhflow_open_edges at the start of the step (inflow_nhflow, rkinflow_nhflow)
void nhflow_device::edges(lexer *p)
{
    nhf_host_par H = *H0;
    H.n = int(ne);
    int *a = H.a;
    a[0]=offI[NI_EDG]; a[1]=offI[NI_EDM]; a[2]=offF[NA_EBG]; a[3]=offF[NA_EBF]; a[4]=offF[NA_EDQ]; a[5]=offF[NA_EDH];
    a[6]=offF[NA_U]; a[7]=offF[NA_V]; a[8]=offF[NA_W]; a[9]=offF[NA_UH0]; a[10]=offF[NA_VH0]; a[11]=offF[NA_WH0];
    a[12]=offF[NA_UH1]; a[13]=offF[NA_VH1]; a[14]=offF[NA_WH1];
    a[15] = rk==3 ? int(offF[NA_UH2]) : -1; a[16] = rk==3 ? int(offF[NA_VH2]) : -1; a[17] = rk==3 ? int(offF[NA_WH2]) : -1;
    a[18]=offF[NA_WL]; a[19]=offF[NA_E0]; a[20]=offF[NA_DEP]; a[21]=offB[NB_WET]; a[22]=offF[NA_DZN];
    a[23]=offF[NA_DXN]; a[24]=offF[NA_DYN]; a[25]=int(ne); a[26] = p->B98==0 ? 1 : 0;
    a[27] = int(offF[NA_ECG]);
    run(NHK_edge,H);
}

// iowave::nhflow_open_edges_wl after the level of a stage (fsfinflow_nhflow)
void nhflow_device::edgewl(int Eo, int WLa)
{
    nhf_host_par H = *H0;
    H.n = int(ne);
    int *a = H.a;
    a[0]=offI[NI_EDG]; a[1]=offI[NI_EDM]; a[5]=offF[NA_EDH]; a[18]=offF[WLa]; a[19]=offF[Eo]; a[20]=offF[NA_DEP];
    run(NHK_edgewl,H);
}

// the fluxes of the boundary faces of the open edges (ghostcell::start1V, start2V: inflow, outflow 1)
void nhflow_device::oflux(int part, int Eo)
{
    nhf_host_par H = *H0;
    H.n = int(ofl.size()/5);
    int *a = H.a;
    a[0]=offI[NI_OFL]; a[1]=part; a[2]=offF[NA_UH0]; a[3]=offF[NA_VH0]; a[4]=offF[NA_WH0]; a[5]=offF[NA_U]; a[6]=offF[NA_V];
    a[7]=offF[Eo]; a[8]=offF[NA_DFXD]; a[9]=offF[NA_DFYD];
    a[10]=offF[NA_FXE]; a[11]=offF[NA_FXU]; a[12]=offF[NA_FXV]; a[13]=offF[NA_FXW];
    a[14]=offF[NA_FYE]; a[15]=offF[NA_FYU]; a[16]=offF[NA_FYV]; a[17]=offF[NA_FYW];
    run(NHK_oflux,H);
}

// the edge mass balance (B 529, iowave::nhflow_mass_balance at the start of the next step): the continuity fluxes of the
// last stage and the level of the device
void nhflow_device::balance(lexer *p, fdm_nhf *d)
{
    std::string e;
    be->sync(e);

    if(bits==64)
    {
    get<double>(NA_FXE,d->FEx,N);
    get<double>(NA_FYE,d->FEy,N);
    get<double>(NA_WL,d->WL.V,NS);
    }
    else
    {
    get<float>(NA_FXE,d->FEx,N);
    get<float>(NA_FYE,d->FEy,N);
    get<float>(NA_WL,d->WL.V,NS);
    }
}

void nhflow_device::wave_targets(lexer *p, double t)
{
    double ph=0.0, rp=0.0;
    int on=0;
    pflow->nhflow_device_zones_time(p,t,ph,rp,on);

    H0->wph = ph;
    H0->wrp = rp;
    H0->wsw = wsw | (on ? 16 : 0);

    // an irregular wave: cos and sin of - w t - e of the components at t (wave_lib_irregular_1st::cache_time)
    if(!irrwe.empty())
    {
    const long M = long(irrwe.size()/2);
    std::vector<double> tm(2*M);
    for(long m=0; m<M; ++m)
    {
    const double b = -irrwe[2*m]*t - irrwe[2*m+1];
    tm[2*m] = cos(b);
    tm[2*m+1] = sin(b);
    }
    if(bits==64) put<double>(NA_ITM,tm.data(),2*M); else put<float>(NA_ITM,tm.data(),2*M);
    }

    nhf_host_par K = *H0;
    K.i0 = K.j0 = K.k0 = 0;
    K.ni = int(nz);
    K.nj = 1;
    K.nk = K.knoz;
    int *a = K.a;
    a[0]=offI[NI_ZCI]; a[1]=offI[NI_ZCJ]; a[2]=offB[NB_ZFL]; a[3]=offF[NA_WVC]; a[4]=offF[NA_ZPH]; a[5]=offF[NA_ZET];
    a[6]=offF[NA_TU]; a[7]=offF[NA_TV]; a[8]=offF[NA_TW]; a[9]=offF[NA_WL]; a[10]=offF[NA_BED]; a[11]=offF[NA_ZP];
    a[12]=offF[NA_ICP]; a[13]=offF[NA_ICS]; a[14]=offF[NA_ISS]; a[15]=offF[NA_ITM];
    run(NHK_wtarget,K);
}

// ---------------------------------------------------------------------------------------------------------------------
// the open sides of a coast (iowave::nhflow_device_lateral): the columns of the zones and of the strips next to them go
// to the fields of fdm_nhf, the host relaxes the zones and sets the ghost cells of the edges, and they go back
// ---------------------------------------------------------------------------------------------------------------------

namespace
{
    // the time of the host in the sides
    struct lat_clock
    {
        double &t;
        std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
        explicit lat_clock(double &q) : t(q) {}
        ~lat_clock() {t += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();}
    };
}

template<class R> void nhflow_device::lateral_columns(lexer *p, int a, double *v, bool in, bool zone)
{
    R *f = (R*)F + offF[a];
    const bool sl = a==NA_WL || (a>=NA_E0 && a<=NA_E2);

    host_par(int(lci.size()),[&](int q0, int q1)
    {
        for(int q=q0; q<q1; ++q)
        if(!zone || lz[q]!=0)
        {
            const int i = lci[q], j = lcj[q];
            const long c = sl ? long(IJ) : (long(i-p->imin)*p->jmax + (j-p->jmin))*p->kmax - p->kmin;

            for(int k=0; k<(sl ? 1 : p->knoz); ++k)
            if(in)
            v[c+k] = double(f[c+k]);
            else
            f[c+k] = R(v[c+k]);
        }
    });
}

// the launches so far, the wet and deep flags
void nhflow_device::lateral_sync(lexer *p)
{
    const auto t0 = std::chrono::steady_clock::now();
    std::string err;
    be->sync(err);
    ++nsync;
    twait += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();

    for(size_t q=0; q<lci.size(); ++q)
    {
        const int i = lci[q], j = lcj[q];
        p->wet[IJ]  = B[offB[NB_WET]+IJ];
        p->deep[IJ] = B[offB[NB_DEEP]+IJ];
    }
}

void nhflow_device::lateral_start(lexer *p)
{
    lateral_sync(p);
    const lat_clock clock(tlat);

    auto col = [&](int a, double *v, bool in, bool zone)
    {
        if(bits==64) lateral_columns<double>(p,a,v,in,zone); else lateral_columns<float>(p,a,v,in,zone);
    };

    // the level is eta (single precision)
    double *f[6] = {pd->U,pd->V,pd->W,pd->UH,pd->VH,pd->WH};
    const int g[6] = {NA_U,NA_V,NA_W,NA_UH0,NA_VH0,NA_WH0};
    for(int m=0; m<6; ++m)
    col(g[m],f[m],true,false);
    col(NA_E0,pd->eta.V,true,false);

    for(size_t q=0; q<lci.size(); ++q)
    {
        const int i = lci[q], j = lcj[q];
        pd->WL(i,j) = pd->eta(i,j) + pd->depth(i,j);
    }

    std::vector<double> eh;
    pflow->nhflow_device_lateral_start(p,pd,hpgc,wv,eh);

    // the ghost cells of the edges, for all stages (iowave::nhflow_open_edges_rk)
    auto ghosts3 = [&](auto r)
    {
        using R = decltype(r);
        R *X = (R*)F;

        for(size_t e=0; e<eh.size(); ++e)
        if(eh[e]>0.0)
        {
            const int i = wv.ei[e], j0 = wv.ej[e], dj = wv.es[e]==3 ? -1 : 1;

            X[offF[NA_EDH]+2*e] = R(eh[e]);
            X[offF[NA_EDH]+2*e+1] = R(eh[e]-pd->depth(i,j0));

            for(int s=1; s<=3; ++s)
            {
                const int j = j0+s*dj;

                for(int k=0; k<p->knoz; ++k)
                for(int m=0; m<6; ++m)
                {
                X[offF[g[m]]+IJK] = R(f[m][IJK]);

                if(m>=3)
                for(int t=1; t<rk; ++t)
                X[offF[g[m]+3*t]+IJK] = R(f[m][IJK]);
                }
            }
        }
    };

    if(bits==64) ghosts3(double(0.0)); else ghosts3(float(0.0f));
}

void nhflow_device::lateral_level(lexer *p, int Eo)
{
    lateral_sync(p);
    const lat_clock clock(tlat);

    auto col = [&](int a, double *v, bool in)
    {
        if(bits==64) lateral_columns<double>(p,a,v,in,true); else lateral_columns<float>(p,a,v,in,true);
    };

    col(Eo,pd->eta.V,true);

    for(size_t q=0; q<lci.size(); ++q)
    {
        const int i = lci[q], j = lcj[q];
        pd->WL(i,j) = pd->eta(i,j) + pd->depth(i,j);
    }

    pflow->nhflow_device_lateral_level(p,pd);

    // the wet columns: the dry ones keep the level of nhk_level
    auto put = [&](auto r)
    {
        using R = decltype(r);
        R *X = (R*)F;

        for(size_t q=0; q<lci.size(); ++q)
        if(lz[q]!=0)
        {
            const int i = lci[q], j = lcj[q];

            if(p->wet[IJ]!=1 || p->deep[IJ]!=1)
            continue;

            X[offF[Eo]+IJ] = R(pd->WL(i,j) - pd->depth(i,j));
            X[offF[NA_WL]+IJ] = R(pd->WL(i,j));
        }
    };

    if(bits==64) put(double(0.0)); else put(float(0.0f));
}

void nhflow_device::lateral_vel(lexer *p, int UHo, int VHo, int WHo)
{
    lateral_sync(p);
    const lat_clock clock(tlat);

    double *f[6] = {pd->U,pd->V,pd->W,pd->UH,pd->VH,pd->WH};
    const int g[6] = {NA_U,NA_V,NA_W,UHo,VHo,WHo};

    for(int in=1; in>=0; --in)
    {
        for(int m=0; m<6; ++m)
        if(bits==64) lateral_columns<double>(p,g[m],f[m],in==1,true); else lateral_columns<float>(p,g[m],f[m],in==1,true);

        if(in==1)
        pflow->nhflow_device_lateral_vel(p,pd);
    }
}

void nhflow_device::step(lexer *p)
{
    // the semi-implicit step (A 510 12/13)
    if(si!=nullptr)
    {
    si_step(p);
    return;
    }

    // the turbulence model at the start of the step (driver_loop_nhflow: nhflow_turbulence::start before the momentum)
    if(tm>0)
    turbulence(p);

    // the background of the zones and the open edges of this step (B 510-514, B 523), the wave on it (B 530)
    background(p);

    if(nz>0)
    wave_targets(p,p->simtime);

    // the open edges at the start of the step (inflow_nhflow, rkinflow_nhflow)
    if(ne>0)
    edges(p);

    if(!lci.empty())
    lateral_start(p);

    for(int s=0; s<rk; ++s)
    stage(p,s);

    nhf_host_par H = *H0;
    int *a = H.a;
    a[0]=offF[NA_U]; a[1]=offF[NA_V]; a[2]=offF[NA_W]; a[3]=offF[NA_WL]; a[4]=offF[NA_OMF]; a[5]=offF[NA_RED];
    a[6]=offB[NB_F4]; a[7]=offB[NB_F7]; a[8]=offB[NB_FS4]; a[9]=offB[NB_DRY];
    run(NHK_reduce,H);

    be->flush();
}

bool nhflow_device::reduce(double *mx, bool &dry, double &wlmin)
{
    const auto t0 = std::chrono::steady_clock::now();

    if(!be->sync(fail))
    return false;

    ++nsync;
    twait += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();

    const long nr = long(H0->knox)*NHF_RED;
    std::vector<double> r(8*nr);

    if(bits==64)
    get<double>(NA_RED,r.data(),8*nr);
    else
    get<float>(NA_RED,r.data(),8*nr);

    for(int m=0; m<5; ++m)
    mx[m] = 0.0;

    dry = false;
    bool bad = false;
    wlmin = 1.0e20;

    for(long q=0; q<nr; ++q)
    {
        for(int m=0; m<5; ++m)
        mx[m] = MAX(mx[m],r[8*q+m]);

        if(r[8*q+5]!=0.0)
        dry = true;

        if(r[8*q+6]!=0.0)
        bad = true;

        wlmin = MIN(wlmin,r[8*q+7]);
    }

    if(bad)
    fail = "the state of the device is not finite";

    anydry = dry;

    return !bad;
}

// ---------------------------------------------------------------------------------------------------------------------
// REEF3D_NHFLOW_DEVICE_CHECK: the device against the CPU step from the same state
// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device::check(lexer *p, fdm_nhf *d, double *UH1, double *VH1, double *WH1, double *WL1,
                          std::vector<std::pair<std::string,double>> &res)
{
    std::string err;
    be->sync(err);

    auto field = [&](int a, long n)
    {
        std::vector<double> v(n);
        if(bits==64) get<double>(a,v.data(),n); else get<float>(a,v.data(),n);
        return v;
    };

    int i,j,k;

    auto cmp3 = [&](const char *name, int a, const double *c, int i1, int j1)
    {
        if(c==nullptr || offF[a+1]==offF[a])
        return;

        std::vector<double> v = field(a,N);
        double m=0.0;

        int mi=0,mj=0,mk=0;
        for(i=0; i<i1; ++i)
        for(j=0; j<j1; ++j)
        for(k=0; k<p->knoz; ++k)
        if(fabs(v[IJK]-c[IJK])>m)
        {
        m = fabs(v[IJK]-c[IJK]);
        mi=i; mj=j; mk=k;
        }

        if(getenv("REEF3D_NHFLOW_DEVICE_CHECK_WHERE")!=nullptr && m>0.0)
        {
        i=mi; j=mj; k=mk;
        cout<<"   "<<name<<" at "<<i<<" "<<j<<" "<<k<<": device "<<v[IJK]<<" CPU "<<c[IJK]<<endl;
        }

        res.push_back(std::make_pair(std::string(name),m));
    };

    auto cmp2 = [&](const char *name, const std::vector<double> &v, const double *c)
    {
        double m=0.0;
        int mi=0,mj=0;

        for(i=0; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        if(fabs(v[IJ]-c[IJ])>m)
        {
        m = fabs(v[IJ]-c[IJ]);
        mi=i; mj=j;
        }

        if(getenv("REEF3D_NHFLOW_DEVICE_CHECK_WHERE")!=nullptr && m>0.0)
        {
        i=mi; j=mj;
        cout<<"   "<<name<<" at "<<i<<" "<<j<<": device "<<v[IJ]<<" CPU "<<c[IJ]<<", wet "<<p->wet[IJ]<<endl;
        }

        res.push_back(std::make_pair(std::string(name),m));
    };

    const int iu = p->knox-p->ulast;
    const int jv = p->knoy-p->vlast;

    cmp3("UH",NA_UH0,d->UH,p->knox,p->knoy);
    cmp3("VH",NA_VH0,d->VH,p->knox,p->knoy);
    cmp3("WH",NA_WH0,d->WH,p->knox,p->knoy);
    cmp3("U",NA_U,d->U,p->knox,p->knoy);
    cmp3("V",NA_V,d->V,p->knox,p->knoy);
    cmp3("W",NA_W,d->W,p->knox,p->knoy);
    // the turbulence model
    if(tm>0)
    {
    cmp3("KIN",NA_KIN,tkin,p->knox,p->knoy);
    cmp3("EPS",NA_EPS,teps,p->knox,p->knoy);
    cmp3("EV",NA_EV,d->EV,p->knox,p->knoy);
    cmp3("EV0",NA_EV0,d->EV0,p->knox,p->knoy);
    cmp3("EVH",NA_EVH,d->EVH,p->knox,p->knoy);
    if(tqon)
    cmp3("TQ11",NA_TQ,ttq[0],p->knox,p->knoy);

    // the size of the fields of the CPU
    auto big = [&](const char *name, const double *c)
    {
        double m=0.0;
        for(i=0; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        for(k=0; k<p->knoz; ++k)
        m = MAX(m,fabs(c[IJK]));
        res.push_back(std::make_pair(std::string(name),m));
    };
    big("|KIN|",tkin);
    big("|EPS|",teps);
    big("|EV|",d->EV);
    }

    cmp3("UH stage 1",NA_UH1,UH1,p->knox,p->knoy);
    cmp3("VH stage 1",NA_VH1,VH1,p->knox,p->knoy);
    cmp3("WH stage 1",NA_WH1,WH1,p->knox,p->knoy);
    cmp3("FEx (last stage)",NA_FXE,d->FEx,iu,p->knoy);
    cmp3("Fx W (last stage)",NA_FXW,d->Fx,iu,p->knoy);
    cmp3("Fz W (last stage)",NA_FZW,d->Fz,p->knox,p->knoy);

    if(keep_speeds)
    {
    cmp3("Ss (last stage)",NA_SXL,d->Ss,iu,p->knoy);
    cmp3("Sn (last stage)",NA_SXR,d->Sn,iu,p->knoy);
    }

    if(p->j_dir==1)
    {
    cmp3("FEy (last stage)",NA_FYE,d->FEy,p->knox,jv);
    cmp3("Fy W (last stage)",NA_FYW,d->Fy,p->knox,jv);
    }

    cmp2("eta",field(NA_E0,NS),d->eta.V);
    cmp2("WL",field(NA_WL,NS),d->WL.V);

    // the wet and deep flags: the columns where they differ
    {
    int nw=0, nd=0;
    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
    if(int(B[offB[NB_WET]+IJ])!=(p->wet[IJ]!=0 ? 1 : 0)) ++nw;
    if(int(B[offB[NB_DEEP]+IJ])!=(p->deep[IJ]!=0 ? 1 : 0)) ++nd;
    }
    res.push_back(std::make_pair(std::string("wet flags differ"),double(nw)));
    res.push_back(std::make_pair(std::string("deep flags differ"),double(nd)));
    }
    cmp2("detadt",field(NA_DET,NS),d->detadt.V);
    if(brk)
    cmp2("vb",field(NA_VB,NS),d->vb.V);
    cmp2("ETAs (last stage)",field(NA_ETS,NS),d->ETAs.V);
    cmp2("Ds (last stage)",field(NA_DS,NS),d->Ds.V);

    {
    std::vector<double> e1 = field(NA_E1,NS), w1(NS);
    for(long q=0; q<NS; ++q)
    w1[q] = e1[q] + ((bits==64) ? ((double*)F)[offF[NA_DEP]+q] : double(((float*)F)[offF[NA_DEP]+q]));
    if(WL1!=nullptr)
    cmp2("WL stage 1",w1,WL1);
    }

    {
    std::vector<double> v = field(NA_OMF,NF);
    double m=0.0;

    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    for(k=0; k<p->knoz+1; ++k)
    m = MAX(m,fabs(v[FIJK]-d->omegaF[FIJK]));

    res.push_back(std::make_pair(std::string("omegaF"),m));
    }

    // the projection: the pressure, the sigma metrics of the last stage
    if(nh)
    {
    auto cmpf = [&](const char *name, int a, const double *c)
    {
        std::vector<double> v = field(a,NF);
        double m=0.0;
        int mi=0,mj=0,mk=0;

        for(i=0; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        for(k=0; k<p->knoz+1; ++k)
        if(p->flag7[FIJK]>0 && fabs(v[FIJK]-c[FIJK])>m)
        {
        m = fabs(v[FIJK]-c[FIJK]);
        mi=i; mj=j; mk=k;
        }

        if(getenv("REEF3D_NHFLOW_DEVICE_CHECK_WHERE")!=nullptr && m>0.0)
        {
        i=mi; j=mj; k=mk;
        cout<<"   "<<name<<" at "<<i<<" "<<j<<" "<<k<<": device "<<v[FIJK]<<" CPU "<<c[FIJK]<<endl;
        }

        res.push_back(std::make_pair(std::string(name),m));
    };

    cmpf("P",NA_P,d->P);

    // the rows of the last solve against the CPU's (d->M, d->rhsvec of its last stage)
    if(!hrows.empty())
    {
    static const char *rn[8] = {"M p","M n","M s","M w","M e","M t","M b","rhs"};
    const long nr = long(hrows.size()/8);
    for(int c=0; c<8; ++c)
    {
    const double *cv = c==0 ? d->M.p.data() : c==1 ? d->M.n.data() : c==2 ? d->M.s.data() : c==3 ? d->M.w.data() : c==4 ? d->M.e.data() : c==5 ? d->M.t.data() : c==6 ? d->M.b.data() : d->rhsvec.V.data();
    double mm=0.0; long mr=0;
    for(long r=0; r<nr; ++r)
    if(fabs(hrows[8*r+c]-cv[r])>mm)
    {
    mm = fabs(hrows[8*r+c]-cv[r]);
    mr = r;
    }
    if(getenv("REEF3D_NHFLOW_DEVICE_CHECK_WHERE")!=nullptr && mm>0.0)
    cout<<"   "<<rn[c]<<" row "<<mr<<": device "<<hrows[8*mr+c]<<" CPU "<<cv[mr]<<endl;
    res.push_back(std::make_pair(std::string(rn[c])+" (last stage)",mm));
    }
    }
    // (with a turbulence model the CPU has the metrics of the final level, nhflow_momentum_RK2/RK3::start)
    if(tm==0)
    {
    cmpf("sigx (last stage)",NA_SGX,p->sigx);
    cmpf("sigy (last stage)",NA_SGY,p->sigy);
    cmpf("sigxx (last stage)",NA_SGXX,p->sigxx);
    cmp2("sigz (last stage)",field(NA_SGZ,NS),p->sigz);
    }
    }
}
