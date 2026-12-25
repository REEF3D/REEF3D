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

#include"seastate_f.h"
#include"seastate_transfer.h"
#include"seastate_vtp.h"
#include"fdm_seastate.h"
#include"seastate_grid.h"
#include"seastate_store.h"
#include"seastate_param.h"
#include"seastate_dispersion.h"
#include"seastate_implicit.h"
#include"seastate_exchange.h"
#include"sliceint4.h"
#include"slice4.h"
#include"lexer.h"
#include"ghostcell.h"
#include<algorithm>
#include<cmath>
#include<iomanip>
#include<iostream>
#include<mpi.h>

/*--------------------------------------------------------------------
Diffraction from an FNPF transfer function (A 718 3, seastate_transfer)

  transfer_ini   reads seastate-transfer.r3k and maps it on the wet cells
                 of the rank (halo included)
  transfer       after the parameters of a step: the incident spectrum at
                 the reference points, the companion solution, the wave
                 parameters of the cells of the box from the corrected
                 spectra; Hs of the solver goes to the field Hs_SEASTATE
                 of the VTP files
  companion      the waves that K stands for as SEASTATE carries them
                 through the box: the stationary transport without source
                 terms, the cells around the box held at the incident
                 spectrum: offshore of it with the shoaling to their
                 depth, else with at most the energy of K at the edge
                 of the box, in a shadow at most the spectrum of the
                 run. Only the box
                 and the cells next to it have storage and are solved. In
                 a nonstationary run every step starts from the solution
                 of the last one
                 The loss of the surroundings (loss_...) for the
                 cells in the shadow follows
  spectrum       the spectrum that SEASTATE gives out for a cell (nesting
                 A 785, handover A 760, collocation A 787): corrected in
                 the box
--------------------------------------------------------------------*/

void seastate_f::transfer_ini(lexer *p, ghostcell *pgc)
{
    ptrans = new seastate_transfer;
    std::string err;

    // the cells of the rank with the halo, their faces
    const int m = p->margin, mj = p->jmargin, ni = p->knox+2*m, nj = p->knoy+2*mj;
    std::vector<double> xf(ni+1), yf(nj+1);
    for(int n=0; n<=ni; ++n)
    xf[n] = p->XN[n-m+marge];
    for(int n=0; n<=nj; ++n)
    yf[n] = p->YN[n-mj+marge];

    auto use = [&](int a, int b) {return e->wet(a-m,b-mj)==1 && e->N->spec(a-m,b-mj)!=nullptr;};

    bool ok = ptrans->open("seastate-transfer.r3k",err);

    // the cells of the companion solution: the box and two wet cells around it (mask); the cells outside the box are not
    // solved (thold)
    std::vector<int> mask(size_t(p->imax)*p->jmax,0);
    thold = new sliceint4(p);
    if(ok)
    {
        IMALOOP
        JMALOOP
        {
        const bool in = ptrans->inside(p->XP[IP],p->YP[JP]);
        (*thold)(i,j) = in ? 0 : 1;
            if(in)
            for(int a=std::max(i-2,p->imin); a<=std::min(i+2,p->imin+p->imax-1); ++a)
            for(int b=std::max(j-2,p->jmin); b<=std::min(j+2,p->jmin+p->jmax-1); ++b)
            if(e->wet.V[(a-p->imin)*p->jmax + (b-p->jmin)]>0)
            mask[size_t(a-p->imin)*p->jmax + (b-p->jmin)] = 1;
        }

    auto ring = [&](int a, int b)
    {
        const int c = a-m-p->imin, d = b-mj-p->jmin;
        return c>=0 && d>=0 && c<p->imax && d<p->jmax && mask[size_t(c)*p->jmax+d]==1;
    };
    ok = ptrans->map(xf,yf,use,ring,err);
    }

    // the reference points: the cell of each on the rank that holds it
    double nref = 0.0;
    if(ok)
    {
        for(size_t n=0; n<ptrans->xref.size(); ++n)
        ILOOP
        JLOOP
        if(p->XN[IP]<=ptrans->xref[n] && ptrans->xref[n]<p->XN[IP1] && p->YN[JP]<=ptrans->yref[n] && ptrans->yref[n]<p->YN[JP1])
        if(use(i+m,j+mj))
        {
        tref_i.push_back(i);
        tref_j.push_back(j);
        }
    nref = double(tref_i.size());
    }

    ok = pgc->globalmin(ok ? 1.0 : 0.0)>0.5;
    nref = pgc->globalsum(nref);

    if(ok && !(nref>0.0))
    err = "no reference point of seastate-transfer.r3k lies in a wet cell of the domain";

    if(!ok || !(nref>0.0))
    {
        if(p->mpirank==0)
        cout<<endl<<"SEASTATE input error  --  A 718 3: "<<(err.empty() ? std::string("seastate-transfer.r3k cannot be read on all ranks") : err)<<endl<<endl;

        pgc->final(true);
    }

    tref_n = nref;

    // cells of the box without the halo
    double nin = 0.0;
    SLICELOOP4
    if(ptrans->covers(i+m,j+mj))
    {
    nin += 1.0;
    tbox[0] = std::min(tbox[0],double(p->XN[IP]));
    tbox[1] = std::min(tbox[1],double(p->YN[JP]));
    tbox[2] = std::max(tbox[2],double(p->XN[IP1]));
    tbox[3] = std::max(tbox[3],double(p->YN[JP1]));
    }
    nin = pgc->globalsum(nin);

    HsN = new slice4(p);

    tG = new seastate_store(p->imin,p->jmin,p->imax,p->jmax,e->grid->nbin,p->A704);
    tG->build(mask.data());
    ptsolv = new seastate_implicit(p,e);
    ptsolv->geographic_order(p->A796);
    ptsolv->threads(p->A798);
    ptsolv->skip(thold);
    if(pobs!=nullptr)
    ptsolv->obstacles(pobs);

    if(p->mpirank==0)
    {
    const double pi = 3.14159265358979323846;
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction from an FNPF transfer function (A 718 3): seastate-transfer.r3k, "<<ptrans->nx<<" x "<<ptrans->ny
        <<" points of "<<ptrans->dx<<" x "<<ptrans->dy<<" m, "<<ptrans->nf<<" bands "<<ptrans->f0-0.5*ptrans->df<<" to "
        <<ptrans->f0+(double(ptrans->nf)-0.5)*ptrans->df<<" Hz, "<<ptrans->nd<<" directions "<<ptrans->th0*180.0/pi<<" to "
        <<(ptrans->th0+double(ptrans->nd-1)*ptrans->dth)*180.0/pi<<" deg; "<<setprecision(8)<<nin<<" wet cells in the box, "<<nref<<" of "
        <<ptrans->xref.size()<<" reference points; ";
    if(p->A740==1)
    cout<<"Hs at most "<<setprecision(4)<<p->A741_gamma<<" d (A 741)"<<endl;
    else
    cout<<"no limit by breaking (A 740 0)"<<endl;
    cout.precision(pr);
    }
}

void seastate_f::transfer(lexer *p, ghostcell *pgc)
{
    const seastate_grid &g = *e->grid;

    // the incident spectrum: the mean over the reference points, brought to the depth of the generation zone of the
    // FNPF run by the energy flux
    std::vector<double> mine(size_t(g.nbin),0.0), Ein(size_t(g.nbin),0.0);
    for(size_t n=0; n<tref_i.size(); ++n)
    {
    const float *N = e->N->spec(tref_i[n],tref_j[n]), *c = e->cg->spec(tref_i[n],tref_j[n]);
        for(int l=0; l<g.nsig; ++l)
        {
        const double f = (ptrans->h0>0.0 ? double(c[l])/seastate_cg(g.sig[l],seastate_wavenumber(g.sig[l],ptrans->h0),ptrans->h0) : 1.0)/tref_n;
        for(int m=0; m<g.ndir; ++m)
        mine[size_t(l)*g.ndir+m] += f*g.sig[l]*double(N[g.bin(l,m)]);
        }
    }
    MPI_Allreduce(mine.data(),Ein.data(),g.nbin,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    ptrans->incident(g,Ein);
    companion(p,pgc);

    // the loss of the surroundings for the cells in the shadow
    ptrans->loss_start(g,-pgc->globalmax(-tbox[0]),-pgc->globalmax(-tbox[1]),pgc->globalmax(tbox[2]),pgc->globalmax(tbox[3]));
    SLICELOOP4
    if(e->wet(i,j)==1 && ptrans->covers(i+p->margin,j+p->jmargin))
    ptrans->loss_add(g,i+p->margin,j+p->jmargin,(p->XN[IP1]-p->XN[IP])*(p->YN[JP1]-p->YN[JP]),e->N->spec(i,j),tG->spec(i,j));
    std::vector<double> lsum(ptrans->loss_sum.size());
    MPI_Allreduce(ptrans->loss_sum.data(),lsum.data(),int(lsum.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    ptrans->loss_sum.swap(lsum);
    ptrans->loss_finish(g);

    // the parameters of the cells of the box from the corrected spectra
    seastate_param sp;
    double hm = 0.0, hs = 0.0;

    IMALOOP
    JMALOOP
    {
    (*HsN)(i,j) = e->Hs(i,j);

        if(e->wet(i,j)==1 && ptrans->covers(i+p->margin,j+p->jmargin))
        {
        sp.compute(g,spectrum(p,i,j));
        e->Hs(i,j)     = sp.Hs;
        e->Tm01(i,j)   = sp.Tm01;
        e->Tm10(i,j)   = sp.Tm10;
        e->Tp(i,j)     = sp.Tp;
        e->dir(i,j)    = sp.dir;
        e->spread(i,j) = sp.spread;
        }
    }

    SLICELOOP4
    if(e->wet(i,j)==1)
    {
    hm = std::max(hm,e->Hs(i,j));
    hs += e->Hs(i,j);
    }

    hsmax  = pgc->globalmax(hm);
    hsmean = cells_active>0.0 ? pgc->globalsum(hs)/cells_active : 0.0;
}

void seastate_f::companion(lexer *p, ghostcell *pgc)
{
    const seastate_grid &g = *e->grid;
    std::vector<float> Nin(g.nbin), Ned;

    // the part of the incident waves that K covers, at the depth of the generation zone
    std::vector<double> c0(g.nsig,0.0);
    for(int l=0; l<g.nsig; ++l)
    {
    if(ptrans->h0>0.0)
    c0[l] = seastate_cg(g.sig[l],seastate_wavenumber(g.sig[l],ptrans->h0),ptrans->h0);
    for(int m=0; m<g.ndir; ++m)
    Nin[g.bin(l,m)] = float(ptrans->covered[size_t(l)*g.ndir+m]/g.sig[l]);
    }

    // around the box: the incident waves, offshore of it with the energy flux of the generation zone, else with at most
    // the energy of K at the edge; where that is in the shadow (less than half of the incident energy, over from 75 to
    // 25 %) at most the spectrum of the run
    IMALOOP
    JMALOOP
    if((*thold)(i,j)==1 && e->wet(i,j)==1 && tG->spec(i,j)!=nullptr)
    {
    float *M = tG->spec(i,j);
    const float *c = e->cg->spec(i,j), *N = e->N->spec(i,j);
    const bool off = ptrans->offshore(p->XP[IP],p->YP[JP]);
    if(!off)
    ptrans->waves(g,i+p->margin,j+p->jmargin,Ned);

        for(int l=0; l<g.nsig; ++l)
        {
        double f = 1.0, lit = 1.0;
            if(off && c0[l]>0.0 && c!=nullptr && c[l]>0.0f)
            f = c0[l]/double(c[l]);

            if(!off)
            {
            double ek = 0.0, ei = 0.0;
                for(int m=0; m<g.ndir; ++m)
                {
                ek += double(Ned[g.bin(l,m)])*g.dth[m];
                ei += double(Nin[g.bin(l,m)])*g.dth[m];
                }
            f = ei>0.0 ? std::min(ek/ei,1.0) : 0.0;
            lit = std::min(std::max((f-0.25)/0.5,0.0),1.0);
            }

            for(int m=0; m<g.ndir; ++m)
            {
            const double a = f*double(Nin[g.bin(l,m)]);
            M[g.bin(l,m)] = float(lit*a + (1.0-lit)*std::min(a,double(N[g.bin(l,m)])));
            }
        }
    }

    // the transport of the run on the companion field (the spectra swapped), until its Hs settles
    const bool refraction = (p->A713==1), fshift = (p->A714==1);
    seastate_store *Nk = e->N;
    e->N = tG;
    pex->start(p,pgc,*tG);

    std::vector<double> h0(size_t(p->knox)*p->knoy,0.0);
    const double floor = std::max(0.04*std::sqrt(ptrans->mk),1.0e-6);
    double c = 1.0;
    int it = 0;
        for(it=0; it<60 && c>1.0e-5; ++it)
        {
        ptsolv->iterate(p,pgc,e,pex,nullptr,0.0,Nin,side,refraction,fshift);
        c = 0.0;
            SLICELOOP4
            if((*thold)(i,j)==0 && e->wet(i,j)==1)
            {
            const double h = seastate_param::hs(g,tG->spec(i,j));
            double &o = h0[size_t(i)*p->knoy+j];
            c = std::max(c,std::fabs(h-o)/std::max(h,floor));
            o = h;
            }
        c = pgc->globalmax(c);
        }
    e->N = Nk;
    tit = it;
}

// the spectrum of the cell as SEASTATE gives it out; the pointer holds until the next call
const float *seastate_f::spectrum(lexer *p, int ii, int jj)
{
    const float *N = e->N->spec(ii,jj);

    if(ptrans==nullptr || N==nullptr || e->wet(ii,jj)!=1 || !ptrans->covers(ii+p->margin,jj+p->jmargin))
    return N;

    ptrans->merge(*e->grid,ii+p->margin,jj+p->jmargin,N,tG->spec(ii,jj),p->A740==1 ? p->A741_gamma*e->depth(ii,jj) : 0.0,tspec);
    return tspec.data();
}

// at the end of the run: the share of the incident energy that the transfer function covers
void seastate_f::transfer_report(lexer *p)
{
    if(p->mpirank!=0 || !(ptrans->mt>0.0))
    return;

    const double share = ptrans->mk/ptrans->mt;
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction (A 718 3): Hs "<<4.0*std::sqrt(ptrans->mt)<<" m at the reference points, "<<100.0*share
        <<" % of the energy in the band and the directions of the transfer function (the rest is without it); the companion solution in the box: "
        <<tit<<" iterations in the last step"<<endl;
    cout.precision(pr);
}
