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
#include"ghostcell.h"
#include"wave_lib.h"
#include"met_provider.h"
#include"fnpf_device_waves.h"

//  The generation zone of FNPF for the device (A 300, fnpf_device_waves.h): the targets of fnpf_precalc_relax, for
//  the cases in which they are a first-order irregular wave evaluated per column (B 89 0, B 95 0, one rank, no
//  sources of the zones, no background).  Returns why the device cannot evaluate them, empty if it can.

std::string iowave::fnpf_device_waves(lexer *p, ghostcell *pgc, ::fnpf_device_waves *w)
{
    std::vector<std::string> why;
    auto no = [&](bool c, const char *what){ if(c) why.push_back(what); };

    no(p->B98!=2 || !relax_gen,"no relaxation zone that generates waves (B 98 2)");
    no(gen_lp,"the combined generation (B 98 6)");
    no(p->B89!=0,"the decomposed wave generation (B 89 1)");
    no(p->B95!=0.0,"the step-size consistent zones (B 95)");
    no(zones.has_sources(),"zones with their own wave sources (B 524)");
    no(bg_on,"a background in the zones (B 523)");
    no(met_provider::ib_on(p),"the inverse barometer of the met forcing (W 210 1)");
    no(p->mpi_size>1,"more than one rank");

    wave_irr ir;
    double wdepth = 0.0;
    const bool irr = wave_irregular_c(ir,wdepth);

    no(!irr,"this wave theory (the device has the first-order irregular waves, without B 500 sources and B 530)");

    std::string s;
    for(size_t n=0; n<why.size(); ++n)
    s += (n>0 ? ", " : "") + why[n];

    if(!s.empty() || w==nullptr)
    return s;

    if(!gen_built)
    {
    genzone4_build(p,pgc);
    gdist = 0;
    }

    w->cq.clear(); w->comp.clear(); w->we.clear(); w->cs.clear(); w->ss.clear();
    w->M = ir.M;
    w->wD = wdepth;

    for(int m=0; m<ir.M; ++m)
    {
    const double em = exp(-2.0*ir.k[m]*ir.d);
    const double c[5] = {ir.k[m], em, 1.0/(1.0 - em), ir.A[m], (ir.w[m]*ir.A[m])/ir.k[m]};
    w->comp.insert(w->comp.end(),c,c+5);
    w->we.push_back(ir.w[m]);
    w->we.push_back(ir.e[m]);
    }

    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        PSLICECHECK4
        {
        w->cq.push_back(IJ);

        const double x = xgen(p), y = ygen(p);

        for(int m=0; m<ir.M; ++m)
        {
        const double a = ir.k[m]*(ir.cb[m]*x + ir.sb[m]*y);
        w->cs.push_back(float(cos(a)));
        w->ss.push_back(float(sin(a)));
        }
        }
    }

    return s;
}

//  the targets of the generation zone set to v (eta and Fifsfval as fnpf_precalc_relax fills them): eta_relax and
//  fifsf_relax on a slice of zeros then give the factor of the target in every column
void iowave::fnpf_device_probe(lexer *p, ghostcell *pgc, double v)
{
    if(!gen_built)
    {
    genzone4_build(p,pgc);
    gdist = 0;
    }

    count=0;

    if(relax_gen)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];

        PSLICECHECK4
        {
        eta(i,j) = v;

        if(f_switch==1)
        {
        Fifsfval[count] = v;
        ++count;
        }
        }
    }
}

double iowave::fnpf_device_ramp(lexer *p)
{
    return ramp(p);
}
