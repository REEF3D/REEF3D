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
#include"wave_lib.h"
#include"nhflow_device_waves.h"
#include"met_provider.h"
#include<cmath>

//  The relaxation zones of NHFLOW for the device (A 500, nhflow_device_waves.h): the zones of WL_relax, U_relax,
//  V_relax and W_relax (iowave_nhflow_relax.cpp) with the targets of nhflow_precalc_relax, for the cases in which
//  they are plain relaxations to a wave given as harmonics (B 92 2, 4, 5) and to still water.

std::string iowave::nhflow_device_zones(lexer *p, nhflow_device_waves *w)
{
    std::vector<std::string> why;
    auto no = [&](bool c, const char *what){ if(c) why.push_back(what); };

    no(p->B98!=2,"a wave generation other than the relaxation zone (B 98 2)");
    no(p->B99!=0 && p->B99!=1 && p->B99!=2,"a beach other than the relaxation zone (B 99 1, 2)");
    no(p->B89!=0,"the decomposed wave generation (B 89 1)");
    no(p->B95!=0.0,"the step-size consistent zones (B 95)");
    no(p->B97!=0,"waves on the inflow current (B 97)");
    no(p->W10!=0.0,"an inflow discharge (W 10)");
    no(p->B530>0,"waves on a background (B 530)");
    no(bg_on,"a tidal or current background (B 510-514, B 523)");
    no(gen_lp || beach_lp,"the combined generation and beach (B 98 6, B 99 6)");
    no(zones.has_sources(),"zones with their own wave sources (B 524)");
    no(met_provider::ib_on(p),"the inverse barometer of the met forcing (W 210 1)");

    wave_harm h;
    wave_irr ir;
    double wdepth = 0.0;
    const bool harm = wave_harmonics_c(h,wdepth);
    const bool irr = !harm && wave_irregular_c(ir,wdepth);

    no(!harm && !irr,"this wave theory (the device has B 92 2, 4, 5 and the first-order irregular waves, without B 500 sources)");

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
    w->cs.clear(); w->ss.clear(); w->comp.clear();

    for(size_t zcn=0; zcn<zc_i.size(); ++zcn)
    {
        i = zc_i[zcn];
        j = zc_j[zcn];

        dg = distgen(p);
        db = distbeach(p);

        unsigned char f = 0;

        if(dg<1.0e20)
        f |= 1;

        if(db<1.0e20 && beach_wl)
        f |= 2;

        if(db<1.0e20 && beach_vel)
        f |= 4;

        if(f==0)
        continue;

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
        w->rg.push_back(relax4_wg(i,j));
        w->rb.push_back(relax4_nb(i,j));
        w->kx.push_back(kx);
    }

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
    w->mu = ir.mu;
    w->mv = ir.mv;

    for(int m=0; m<ir.M; ++m)
    {
    const double em = exp(-2.0*ir.k[m]*ir.d);
    const double c[9] = {ir.k[m], em, 1.0/(1.0 - em), ir.A[m], ir.w[m]*ir.A[m]*ir.cb[m], ir.w[m]*ir.A[m]*ir.sb[m],
                         ir.w[m]*ir.A[m], ir.w[m], ir.e[m]};
    w->comp.insert(w->comp.end(),c,c+9);
    }
    }

    return s;
}

// the time of the targets of a step: nhflow_precalc_relax at simtime (wave_eta_c, wave_uvw_c with wavetime = simtime)
void iowave::nhflow_device_zones_time(lexer *p, double &phase, double &rmp, int &on)
{
    wave_harm h;
    double wdepth = 0.0;
    wave_harmonics_c(h,wdepth);

    const double tpi = 2.0*PI;

    phase = fmod(h.phase0 - h.omega*p->simtime,tpi);
    if(phase<0.0)
    phase += tpi;

    rmp = ramp(p);
    on = (p->simtime>=p->wts && p->simtime<=p->wte) ? 1 : 0;
}
