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

#include"iowave.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"host_threads.h"
#include"wave_lib.h"
#include"nhflow_device_waves.h"
#include"met_provider.h"
#include<cmath>

//  The relaxation zones of NHFLOW for the device (N 60, nhflow_device_waves.h): the zones of WL_relax, U_relax,
//  V_relax and W_relax (iowave_nhflow_relax.cpp) with the targets of nhflow_precalc_relax, for the cases in which
//  they are plain relaxations to a wave given as harmonics (B 92 2, 4, 5) and to still water.

std::string iowave::nhflow_device_zones(lexer *p, nhflow_device_waves *w)
{
    std::vector<std::string> why;
    auto no = [&](bool c, const char *what){ if(c) why.push_back(what); };

    no(p->B98!=2 && p->B98!=0,"a wave generation other than the relaxation zone (B 98 2) or none (B 98 0)");
    // B 98 0: iowave::nhflow_inflow_plain sets the x- ghost cells at the start of the step; the device has that only
    // where the x- side is an open edge (B 520 methods 3-6, nhflow_device_edges)
    no(p->B98==0 && p->gcin_count>0 && p->open_xm==0,"an inflow without wave generation (B 98 0) that is not an open edge (B 520)");
    // the open sides of a coast (iowave_nhflow_lateral.cpp): their columns from the host (nhflow_device_lateral)
    no(!lat.empty() && p->M10>1,"the open side of a coast on more than one rank");
    no(!lat.empty() && p->A534==1,"the open side of a coast with the semi-implicit step");
    no(!lat.empty() && w!=nullptr && !lat_built,"the open side of a coast before the initialisation");
    no(p->B99!=0 && p->B99!=1 && p->B99!=2,"a beach other than the relaxation zone (B 99 1, 2)");
    no(p->B89!=0,"the decomposed wave generation (B 89 1)");
    no(p->B95!=0.0 && p->A534!=1,"the step-size consistent zones (B 95)");
    no(p->B97!=0,"waves on the inflow current (B 97)");
    no(p->W10!=0.0,"an inflow discharge (W 10)");
    no(gen_lp || beach_lp,"the combined generation and beach (B 98 6, B 99 6)");

    // source 1 is the wave of B 92
    bool own = p->B500>0;
    for(const bc_zone &q : zones.relax)
    for(int src : q.sources)
    if(src!=1)
    own = true;
    no(zones.has_sources() && (own || lat.empty()),"zones with their own wave sources (B 524)");
    no(met_provider::ib_on(p),"the inverse barometer of the met forcing (W 210 1)");

    wave_harm h;
    wave_irr ir;
    double wdepth = 0.0;
    const bool harm = wave_harmonics_c(h,wdepth);
    const bool irr = !harm && wave_irregular_c(ir,wdepth);

    no(irr && p->B530>0,"first-order irregular waves on a background (B 530)");
    no(!harm && !irr,"this wave theory (the device has B 92 0, 2, 4, 5 and the first-order irregular waves, without B 500 sources; "
                      "B 530 with harmonic waves only)");

    std::string s;
    for(size_t n=0; n<why.size(); ++n)
    s += (n>0 ? ", " : "") + why[n];

    if(!s.empty() || w==nullptr)
    return s;

    // the columns of the zones, in the order of ZCOLLOOP
    if(!zc_built)
    zonecol_build(p);

    const bool beach_wl = p->B99==1 || p->B99==2 || zones.user_beach();
    const bool beach_vel = p->B99==1 || p->B99==2 || beach_relax==1;
    const double tpi = 2.0*PI;

    w->ci.clear(); w->cj.clear(); w->flag.clear(); w->rg.clear(); w->rb.clear(); w->kx.clear();
    w->cs.clear(); w->ss.clear(); w->comp.clear(); w->bg_gen.clear(); w->bg_beach.clear();

    // the background of the zones (B 523): gen_bg, beach_bg of the column
    if(bg_on && !bg_built)
    bg_build(p);

    for(size_t zcn=0; zcn<zc_i.size(); ++zcn)
    {
        i = zc_i[zcn];
        j = zc_j[zcn];

        if(lat_on && lat_col[IJ]>=0)
        continue;

        dg = distgen(p);
        db = distbeach(p);

        unsigned char f = 0;

        // the generation zone relaxes with B 98 2 only (U_relax .. WL_relax)
        if(dg<1.0e20 && p->B98==2)
        f |= 1;

        if(db<1.0e20 && beach_wl)
        f |= 2;

        if(db<1.0e20 && beach_vel)
        f |= 4;

        if(f==0)
        continue;

        // a background in the generation zone, in the beach
        const int bgg = ((f&1) && bg_on) ? gen_bg(p) : -1;
        const int bgb = ((f&6) && bg_on) ? beach_bg(p) : -1;

        if(bgg>=0)
        f |= 8;

        if(bgb>=0)
        f |= 16;

        double kx = 0.0;

        if((f&1) && harm)
        {
        kx = fmod(h.k*xgen(p),tpi);
        if(kx<0.0)
        kx += tpi;
        }

        // the spatial phases of the components (wave_lib_irregular_1st::wave_cache_points: float)
        if(irr)
        for(int m=0; m<ir.M; ++m)
        {
        const double a = ir.k[m]*(ir.cb[m]*xgen(p) + ir.sb[m]*ygen(p));
        w->cs.push_back((f&1) ? double(float(cos(a))) : 0.0);
        w->ss.push_back((f&1) ? double(float(sin(a))) : 0.0);
        }

        w->ci.push_back(i);
        w->cj.push_back(j);
        w->flag.push_back(f);
        // (B 95: the factors of the reference step, relax_stage_factor)
        w->rg.push_back(relax4_wg0!=nullptr ? (*relax4_wg0)(i,j) : relax4_wg(i,j));
        w->rb.push_back(relax4_nb0!=nullptr ? (*relax4_nb0)(i,j) : relax4_nb(i,j));
        w->kx.push_back(kx);
        w->bg_gen.push_back(bgg);
        w->bg_beach.push_back(bgb);
    }

    w->stage = p->B98==2;

    w->us = u_switch;
    w->vs = v_switch;
    w->ws = w_switch;
    w->hs = h_switch;

    w->nh = h.nh;
    w->k = h.k;
    w->omega = h.omega;
    w->phase0 = h.phase0;
    w->depth = h.depth;
    w->cosg = h.cosg;
    w->sing = h.sing;

    for(int n=0; n<5; ++n)
    {
    w->E[n] = h.E[n];
    w->A[n] = h.A[n];
    }

    w->phimean = p->phimean;
    w->wD = wdepth;

    w->irr = irr ? 1 : 0;
    w->M = irr ? ir.M : 0;

    if(irr)
    {
    w->depth = ir.d;
    w->mu = 1.0;   // the directions of the velocities are in the amplitudes (cu, su)
    w->mv = 1.0;

    for(int m=0; m<ir.M; ++m)
    {
    const double em = exp(-2.0*ir.k[m]*ir.d);
    const double c[9] = {ir.k[m], em, 1.0/(1.0 - em), ir.A[m], ir.w[m]*ir.A[m]*ir.cu[m], ir.w[m]*ir.A[m]*ir.su[m],
                         ir.w[m]*ir.A[m], ir.w[m], ir.e[m]};
    w->comp.insert(w->comp.end(),c,c+9);
    }
    }

    return s;
}

// the time t of the targets of a step: nhflow_precalc_relax at simtime (wave_eta_c, wave_uvw_c with wavetime = simtime); the
// semi-implicit step with B 95 at simtime + dt (wavegen_stage_nhflow)
void iowave::nhflow_device_zones_time(lexer *p, double t, double &phase, double &rmp, int &on)
{
    wave_harm h;
    double wdepth = 0.0;
    wave_harmonics_c(h,wdepth);

    const double tpi = 2.0*PI;

    phase = fmod(h.phase0 - h.omega*t,tpi);
    if(phase<0.0)
    phase += tpi;

    // (ramp: simtime, with B 95 wavetime)
    const double tw = p->wavetime;
    p->wavetime = t;
    rmp = ramp(p);
    p->wavetime = tw;
    on = (t>=p->wts && t<=p->wte) ? 1 : 0;
}

// ---------------------------------------------------------------------------------------------------------------------
// The open sides of a coast (iowave_nhflow_lateral.cpp) with the device: the filters, the strips and the history of the
// edges stay on the host, which works on the columns of the zones and the strips (nhflow_device::lateral)
// ---------------------------------------------------------------------------------------------------------------------

int iowave::nhflow_device_lateral(lexer *p, std::vector<int> &ci, std::vector<int> &cj, std::vector<unsigned char> &zc)
{
    ci.clear(); cj.clear(); zc.clear();

    if(!lat_on)
    return 0;

    ILOOP
    JLOOP
    PSLICECHECK4
    {
        bool in = lat_col[IJ]>=0;
        const bool z = in;

        for(const lateral_side &S : lat)
        if(S.on && (S.edge==3 ? p->YP[JP]-p->ycoormin : p->ycoormax-p->YP[JP])<=1.25*S.d)
        in = true;

        if(!in)
        continue;

        ci.push_back(i);
        cj.push_back(j);
        zc.push_back(z ? 1 : 0);
    }

    lat_dev = p->M10==1 && !ci.empty();

    return int(ci.size());
}

// the state of the start of the step in the fields of d (the columns of nhflow_device_lateral)
void iowave::nhflow_device_lateral_start(lexer *p, fdm_nhf *d, ghostcell *pgc, const nhflow_device_waves &w, std::vector<double> &eh)
{
    nhflow_lateral_targets(p,d,pgc);

    for(int side : {3,4})
    if(open_coast(side) && (side==3 ? p->open_ym : p->open_yp)==1)
    nhflow_lateral_edge(p,d,side,side==3 ? 3 : 2,side==3 ? -1 : 1,d->U,d->V,d->W,d->UH,d->VH,d->WH,d->WL);

    eh.assign(w.ei.size(),0.0);
    for(size_t m=0; m<w.ei.size(); ++m)
    if(open_coast(w.es[m]))
    {
        i = w.ei[m];
        j = w.ej[m];
        eh[m] = edge_h[size_t(w.es[m]-1)*size_t(p->imax*p->jmax) + IJ];
    }
}

// the columns of a part are relaxed in one thread, the filters are made before
void iowave::nhflow_device_lateral_level(lexer *p, fdm_nhf *d)
{
    if(h_switch!=1 || lat_cl.empty())
    return;

    const double r = ramp(p);
    const int n = p->imax*p->jmax;
    nhflow_lateral_filter(lat_wl,n);

    host_par(int(lat_cl.size()/3),[&](int q0, int q1)
    {
        for(int q=q0; q<q1; ++q)
        {
            const int i = lat_cl[3*size_t(q)], j = lat_cl[3*size_t(q)+1];

            WETDRYDEEP
            d->WL(i,j) = nhflow_lateral_relax(p,lat_wl,n,IJ,d->depth(i,j) + r*eta(i,j),d->WL(i,j),0,d->depth(i,j),i,j,0);
        }
    });
}

void iowave::nhflow_device_lateral_vel(lexer *p, fdm_nhf *d)
{
    const int n = p->imax*p->jmax*(p->kmax+2);
    const double r = ramp(p);

    struct {bool on; lowpass *lp; double *tg, *f; int m;} const v[6] =
    {
        {u_switch==1, &lat_u,  uval,  d->U,  1},
        {u_switch==1, &lat_uh, UHval, d->UH, 2},
        {v_switch==1, &lat_v,  vval,  d->V,  3},
        {v_switch==1, &lat_vh, VHval, d->VH, 4},
        {w_switch==1, &lat_wv, wval,  d->W, -1},
        {w_switch==1, &lat_wh, WHval, d->WH,-1}
    };

    for(const auto &q : v)
    if(q.on)
    nhflow_lateral_filter(*q.lp,n);

    host_par(int(lat_cl.size()/3),[&](int q0, int q1)
    {
        for(int q=q0; q<q1; ++q)
        {
            const int i = lat_cl[3*size_t(q)], j = lat_cl[3*size_t(q)+1];
            int c = lat_cl[3*size_t(q)+2];

            for(int k=0; k<p->knoz; ++k)
            PCHECK
            {
                WETDRYDEEP
                for(const auto &e : v)
                if(e.on)
                e.f[IJK] = nhflow_lateral_relax(p,*e.lp,n,IJK,r*e.tg[c],e.f[IJK],e.m,0.0,i,j,k);

                ++c;
            }
        }
    });
}
