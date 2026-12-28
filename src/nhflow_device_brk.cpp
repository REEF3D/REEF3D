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

#include"nhflow_device.h"
#include"nhflow_device_kernels.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ioflow.h"
#include<cmath>
#include<iostream>
#include<vector>

// Wave breaking on the device (N 60): A 550 1 (steepness and deta/dt, the viscosity A 557; nhflow_breaking::breaking_baquet)
// and A 550 3 (Kennedy et al. 2000; breaking_kennedy) with the filtered onset A 542, the limits A 579, A 582, the thin water
// A 553, the swash A 597, A 598, the share of the layer faces A 556 (nhk_dmat) and the production of k A 543 (nhk_tpk).

std::string nhflow_device::brk_unsupported(lexer *p)
{
    if(p->A550<=0)
    return "";

    if(p->A550!=1 && p->A550!=3)
    return "the breaking model A 550 "+std::to_string(p->A550)+" (the device has A 550 1 and 3)";

    if(p->A550==1 && p->A552>0)
    return "the filter of the breaking model (A 552)";

    if(p->A512!=2 && !(p->A512==0 && p->A560>0))
    return "wave breaking without the implicit diffusion (A 512 2)";

    if(p->geo_curv==1)
    return "wave breaking on the curvilinear grid";

    // (S 137, the turbulence of the plunging jet, only acts on the sediment)
    if(p->S137>0.0)
    return "the plunging jet (S 137)";

    return "";
}

// the columns in the relaxation zones, no breaking there (nhflow_breaking::breaking_zones, A 550 3)
void nhflow_device::brk_ini(lexer *p)
{
    const int marge = H0->mg;
    int i,j;
    std::vector<double> b;

    for(long q=0; q<NS; ++q)
    B[offB[NB_BRZ]+q] = 0;

    if(p->A550<2 || pflow==nullptr)
    return;

    pflow->relax_boxes(p,b);

    SLICELOOP4
    {
    const double x = p->XP[IP];
    const double y = p->YP[JP];

        for(size_t q=0; q+3<b.size(); q+=4)
        if(x>=b[q] && x<=b[q+1] && (p->j_dir==0 || (y>=b[q+2] && y<=b[q+3])))
        B[offB[NB_BRZ]+IJ] = 1;
    }
}

// Ex, Ey of the level of the stage input with its wet columns (nhflow_sigma_update)
void nhflow_device::brk_slope(lexer *p, int Ei)
{
    nhf_host_par K = *H0;
    columns(K);
    int *a = K.a;
    a[0]=offF[Ei]; a[1]=offF[NA_DXP]; a[2]=offF[NA_DYP]; a[3]=offF[NA_EX]; a[4]=offF[NA_EY]; a[5]=offB[NB_WET];
    run(NHK_brslope,K);
}

void nhflow_device::breaking(lexer *p, int s, int Eo)
{
    const int marge = H0->mg;
    const bool on = p->count>1;
    const bool print = p->mpirank==0 && p->count%p->P12==0;
    std::string err;

    // the results of nhk_brrow (what: 1 the widths, 2 the counts, 3 both): the host waits for them
    double band=0.0, r2=0.0, nbr=0.0, non=0.0, xon=0.0;

    auto rows = [&](int what)
    {
        nhf_host_par K = *H0;
        K.n = K.knox;
        K.form = what;
        K.r[0] = p->A502;
        K.r[1] = p->A542;
        K.r[7] = bits==64 ? 0.0 : 2.0e-6;
        int *a = K.a;
        a[0]=offF[NA_WL]; a[1]=offF[NA_DXN]; a[2]=offF[NA_DYN]; a[3]=offF[NA_BRR];
        a[4]=offB[NB_WET]; a[5]=offB[NB_BRZ]; a[6]=offB[NB_BRF]; a[7]=offB[NB_BRD];
        run(NHK_brrow,K);

        be->sync(err);
        ++nsync;

        band = r2 = nbr = non = xon = 0.0;

        for(int ii=0; ii<K.knox; ++ii)
        {
            double v[4];
            for(int m=0; m<4; ++m)
            v[m] = bits==64 ? ((const double*)F)[offF[NA_BRR]+4L*ii+m] : double(((const float*)F)[offF[NA_BRR]+4L*ii+m]);

            band = MAX(band,v[0]);
            r2 = MAX(r2,v[1]);

            if((what&2)!=0)
            {
            nbr += v[2];
            non += v[3];
            xon += v[3]*p->XP[ii+marge];
            }
        }
    };

    nhf_host_par C = *H0;
    columns(C);
    C.dt = p->dt;
    C.ti[0] = (p->periodic2>0 && p->j_dir==1) ? 1 : 0;       // periodic sides in y

    // A 550 1
    if(p->A550==1)
    {
        {
        nhf_host_par K = C;
        K.form = on ? p->A551 : 0;
        K.r[2] = p->A554;
        K.r[6] = p->A555;
        int *a = K.a;
        a[0] = brks ? int(offF[NA_EX]) : int(offF[NA_WL]);
        a[1] = brks ? int(offF[NA_EY]) : int(offF[NA_WL]);
        a[2]=offF[NA_WL]; a[3]=offF[NA_DET]; a[5]=offB[NB_WET]; a[6]=offB[NB_BRD];
        run(NHK_brdet,K);
        }

        {
        nhf_host_par K = C;
        K.wsw = s==0 ? 1 : 0;
        K.a[0]=offB[NB_BRD]; K.a[1]=offB[NB_BRF];
        run(NHK_brflag,K);
        }

        {
        nhf_host_par K = C;
        K.r[0] = p->A557;
        K.a[0]=offF[NA_VB]; K.a[1]=offB[NB_BRF];
        run(NHK_brvb,K);
        }
    }

    // A 550 3
    if(p->A550==3)
    {
        // the ages at the end of the last step
        if(s==0)
        {
        nhf_host_par K = C;
        K.a[0]=offF[NA_AGE]; K.a[1]=offF[NA_AGEN];
        run(NHK_efcopy,K);
        }

        int det = NA_DET;

        // A 542: deta/dt filtered over A 542 h (nhflow_breaking::onset_filter)
        if(p->A542>0.0 && on)
        {
            rows(1);
            const int np = MAX(1, int(ceil(r2/(12.0*2.0*0.25))));

            nhf_host_par K = C;
            K.n = np;
            K.r[1] = p->A542;
            int *a = K.a;
            a[0]=offF[NA_DET]; a[1]=offF[NA_ETF]; a[2]=offF[NA_WL]; a[3]=offF[NA_DXP]; a[4]=offF[NA_DYP];
            a[5]=offB[NB_WET]; a[6]=offB[NB_BRZ];
            K.form = 0;
            run(NHK_brflt,K);

            int f=NA_ETF, h=NA_ETFW;
            K.form = 1;

            for(int q=0; q<np; ++q)
            {
            a[0]=offF[f]; a[1]=offF[h];
            run(NHK_brflt,K);
            std::swap(f,h);
            }

            det = f;
        }

        {
        nhf_host_par K = C;
        K.form = on ? 1 : 0;
        K.r[2] = p->A554;
        K.r[3] = p->A501;
        K.r[4] = p->A503;
        K.r[5] = p->A504;
        int *a = K.a;
        a[0]=offF[NA_WL]; a[1]=offF[det]; a[2]=offF[NA_AGEN]; a[3]=offF[NA_AGE]; a[4]=offF[NA_VB];
        a[5]=offB[NB_WET]; a[6]=offB[NB_BRZ]; a[7]=offB[NB_BRF]; a[8]=offB[NB_BRD];
        run(NHK_brken,K);
        }

        // the band of A 502 h around the breaking columns, none without one
        if(on)
        rows(3);

        const int nband = nbr>0.0 ? int(band+0.5) : 0;

        int f=NA_VB, h=NA_VBW;

        for(int q=0; q<nband; ++q)
        {
        nhf_host_par K = C;
        K.n = q;
        K.r[0] = p->A502;
        K.r[7] = bits==64 ? 0.0 : 2.0e-6;
        int *a = K.a;
        a[0]=offF[f]; a[1]=offF[h]; a[2]=offF[NA_WL]; a[3]=offF[NA_DXN]; a[4]=offF[NA_DYN];
        a[5]=offB[NB_WET]; a[6]=offB[NB_BRZ];
        run(NHK_brband,K);
        std::swap(f,h);
        }

        if(f!=NA_VB)
        {
        nhf_host_par K = C;
        K.a[0]=offF[f]; K.a[1]=offF[NA_VB];
        run(NHK_efcopy,K);
        }
    }

    // the limits of the viscosity (A 579, A 582 with A 550 3; A 553, A 597)
    {
    nhf_host_par K = C;
    K.form = (p->A550==3 && p->A582>0 ? 1 : 0) | (p->A550==3 && p->A579>0.0 ? 2 : 0) | (p->A597>0.0 ? 4 : 0)
           | (p->A553>0.0 ? 8 : 0);

        if(K.form>0)
        {
        K.r[0] = p->A579;
        K.r[1] = p->A597;
        K.r[2] = p->A598;
        K.r[3] = p->A553;
        K.r[4] = tan(MIN(MAX(double(p->A582),0.0),89.0)*PI/180.0);
        int *a = K.a;
        a[0]=offF[NA_VB]; a[1]=offF[NA_WL]; a[2]=offF[Eo]; a[3]=offF[NA_DET];
        a[4] = brks ? int(offF[NA_EX]) : int(offF[NA_WL]);
        a[5] = brks ? int(offF[NA_EY]) : int(offF[NA_WL]);
        run(NHK_brlim,K);
        }
    }

    ghost(NG_DET,NA_VB);

    // the lines of the CPU step in the log
    if(p->A550==1 && print)
    rows(2);

    if(print)
    cout<<"breaking: "<<long(nbr+0.5)<<endl;

    if(p->A550==3 && p->mpirank==0 && non>0.0 && (p->P12<=1 || p->count%p->P12==0 || p->A542>0.0))
    cout<<"onset: "<<long(non+0.5)<<" columns at x = "<<xon/non<<" t = "<<p->simtime<<endl;
}
