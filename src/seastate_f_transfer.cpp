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
#include"seastate_source.h"
#include"seastate_amr.h"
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
  transfer_level Phase 49: the files of several still water levels,
                 seastate-transfer.r3k, seastate-transfer-2.r3k, -3 ...
                 (version 2, the same points, bands and directions, any
                 order): in every step the transfer function of the
                 water level at the reference points, linear between the
                 two levels next to it, outside of them the nearest one
  transfer       after the parameters of a step: the incident spectrum at
                 the reference points, the companion solution, the wave
                 parameters of the cells of the box from the corrected
                 spectra; Hs of the solver goes to the field Hs_SEASTATE
                 of the VTP files
  companion      the waves that K stands for as SEASTATE carries them
                 through the box: the stationary transport without source
                 terms and without the current, the cells around the box
                 held at the incident spectrum: offshore of it with the
                 shoaling to their depth, else with at most the energy of
                 K at the edge of the box, in a shadow at most the
                 spectrum of the run. Only the box and the cells next to
                 it have storage and are solved. In a nonstationary run
                 every step starts from the solution of the last one.
                 Without the current because K does not know it: with it
                 the refraction of the waves towards a rip current would
                 cancel in E/G, only the breaking there would remain, and
                 the waves would drive the rip instead of slowing it. K of
                 A 718 4 knows the current, and the companion has it too
                 The loss of the surroundings (loss_...) for the
                 cells in the shadow follows
  wake           Phase 48: the corrected waves carried on around the box, a
                 second solution of the run with all its terms: the cells
                 of the box where the weight of the file is 1 are held at
                 the corrected spectra, the others (the edges of the box,
                 land and shallow cells without K, the sea around it) are
                 solved. Stationary: from the spectra of the run until its
                 Hs settles (A 708, A 709); nonstationary: a time level of
                 its own, a step with every step of the run. Without the
                 GSE closure (A 776), which would need its own state
  spectrum       the spectrum that SEASTATE gives out for a cell (nesting
                 A 785, handover A 760, collocation A 787): corrected in
                 the box, that of wake around it
--------------------------------------------------------------------*/

void seastate_f::transfer_ini(lexer *p, ghostcell *pgc)
{
    transfer_clear();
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

    bool ok = ptrans->open(tname,err);

    // Phase 49: further water levels
    for(int n=2; ok && p->A718==3 && std::ifstream("seastate-transfer-"+std::to_string(n)+".r3k").good(); ++n)
    {
        if(tlev.empty())
        {
        tlev.push_back(ptrans);
        ptrans = nullptr;
        }
    tlev.push_back(new seastate_transfer);
    ok = tlev.back()->open("seastate-transfer-"+std::to_string(n)+".r3k",err);
        if(ok && (tlev[0]->ver<2 || !tlev[0]->same(*tlev.back())))
        {
        ok = false;
        err = "seastate-transfer-"+std::to_string(n)+".r3k: the files of several water levels need version 2 and the same points, bands and directions";
        }
    }
    if(!tlev.empty())
    {
    std::sort(tlev.begin(),tlev.end(),[](const seastate_transfer *a, const seastate_transfer *b) {return a->zlev<b->zlev;});
        for(size_t n=1; ok && n<tlev.size(); ++n)
        if(!(tlev[n]->zlev-tlev[n-1]->zlev>1.0e-3))
        {
        ok = false;
        err = "two files of seastate-transfer*.r3k have the same water level";
        }
    ptrans = new seastate_transfer(*tlev[0]);
    }

    // the cells of the companion solution: the box and two wet cells around it (mask); the cells outside the box are not
    // solved (thold)
    std::vector<int> mask(size_t(p->imax)*p->jmax,0);
    const int *act = p->A718==4 ? e->wet0.V : e->wet.V;     // with the cells that the host can flood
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
            if(act[(a-p->imin)*p->jmax + (b-p->jmin)]>0)
            mask[size_t(a-p->imin)*p->jmax + (b-p->jmin)] = 1;
        }

    auto ring = [&](int a, int b)
    {
        const int c = a-m-p->imin, d = b-mj-p->jmin;
        return c>=0 && d>=0 && c<p->imax && d<p->jmax && mask[size_t(c)*p->jmax+d]==1;
    };
    if(tlev.empty())
    ok = ptrans->map(xf,yf,use,ring,err);
    else
    for(size_t n=0; ok && n<tlev.size(); ++n)
    ok = tlev[n]->map(xf,yf,use,ring,err);
    }

    // Phase 50: the patches of the mesh refinement
    if(ok && pamr!=nullptr && pamr->active())
    ok = patches_ini(p,err);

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
    err = "no reference point of "+tname+" lies in a wet cell of the domain";

    if(!ok || !(nref>0.0))
    {
        if(p->mpirank==0)
        cout<<endl<<"SEASTATE input error  --  A 718 "<<p->A718<<": "<<(err.empty() ? tname+" cannot be read on all ranks" : err)<<endl<<endl;

        pgc->final(true);
    }

    tref_n = nref;
    transfer_level(p,pgc,true);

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

    if(HsN==nullptr)
    HsN = new slice4(p);
    p0A740 = (p->A740==1);
    p0A741 = p->A741_gamma;

    tG = new seastate_store(p->imin,p->jmin,p->imax,p->jmax,e->grid->nbin,p->A704);
    tG->build(tpat.empty() ? mask.data() : act);
    ptsolv = new seastate_implicit(p,e);
    ptsolv->geographic_order(p->A796);
    ptsolv->threads(p->A798);
    if(pobs!=nullptr)
    ptsolv->obstacles(pobs);
    ptsolv->hold(thold);

    // Phase 48: the waves around the box
    if(whold==nullptr)
    whold = new sliceint4(p);
    double nout = 0.0, nheld = 0.0;
    transfer_hold(p);

        SLICELOOP4
        if(e->wet(i,j)==1 && (tpat.empty() || pamr->level0_covered(i,j)==0))
        {
            if((*whold)(i,j)==1)
            nheld += 1.0;
            else
            nout += 1.0;
        }
    patches_count(nheld,nout);
    nout = pgc->globalsum(nout);
    nheld = pgc->globalsum(nheld);
    const bool carry = nout>0.0 && nheld>0.0 && p->A776==0;

        if(carry && tW==nullptr)
        {
        tW = new seastate_store(p->imin,p->jmin,p->imax,p->jmax,e->grid->nbin,p->A704);
        tW->build(act);
            if(N0!=nullptr)
            {
            tW0 = new seastate_store(p->imin,p->jmin,p->imax,p->jmax,e->grid->nbin,p->A704);
            tW0->build(act);
            }
        pwsolv = new seastate_implicit(p,e);
        if(psrc!=nullptr)
        pwsrc = new seastate_source(*psrc);
        pwsolv->active_set(active ? p->A782 : 0.0,p);
        pwsolv->lagging(psolv->lagging(),p);
        pwsolv->hold(whold);
        if(kba)
        pwsolv->pipeline(p,pgc);
        }
        else if(!carry)
        {
        delete tW;
        delete tW0;
        tW = tW0 = nullptr;
        }
    patches_stores(carry,tW0!=nullptr);

    if(p->mpirank==0 && msn<2)
    {
    const double pi = 3.14159265358979323846;
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction from "<<(p->A718==4 ? "its own" : "an FNPF")<<" transfer function (A 718 "<<p->A718<<"): "<<tname<<", "<<ptrans->nx<<" x "<<ptrans->ny
        <<" points of "<<ptrans->dx<<" x "<<ptrans->dy<<" m, "<<ptrans->nf<<" bands "<<ptrans->f0-0.5*ptrans->df<<" to "
        <<ptrans->f0+(double(ptrans->nf)-0.5)*ptrans->df<<" Hz, "<<ptrans->nd<<" directions "<<ptrans->th0*180.0/pi<<" to "
        <<(ptrans->th0+double(ptrans->nd-1)*ptrans->dth)*180.0/pi<<" deg; "<<setprecision(8)<<nin<<" wet cells in the box, "<<nref<<" of "
        <<ptrans->xref.size()<<" reference points; ";
    if(p->A740==1)
    cout<<"Hs at most "<<setprecision(4)<<(p->A718==4 ? std::sqrt(2.0) : 1.0)*p->A741_gamma<<" d (A 741)"<<endl;
    else
    cout<<"no limit by breaking (A 740 0)"<<endl;
    if(carry)
    cout<<"SEASTATE diffraction (A 718 "<<p->A718<<"): the corrected waves of "<<long(nheld+0.5)<<" cells carried on through the "<<long(nout+0.5)<<" wet cells around them"<<endl;
    else if(nout>0.0)
    cout<<"SEASTATE diffraction (A 718 "<<p->A718<<"): the "<<long(nout+0.5)<<" wet cells around the box are not corrected"
        <<(p->A776>0 ? " (the GSE closure A 776)" : " (no cell of the box with the full weight)")<<endl;
    cout.precision(pr);
    }
}

// the transfer function away with all that belongs to its box, before another one; the waves around the box stay
void seastate_f::transfer_clear()
{
    delete ptrans;
    delete tG;
    delete ptsolv;
    delete thold;
    ptrans = nullptr;
    tG = nullptr;
    ptsolv = nullptr;
    thold = nullptr;
    tref_i.clear();
    tref_j.clear();
    tzl = -1.0e30;
    tbox[0] = tbox[1] = 1.0e30;
    tbox[2] = tbox[3] = -1.0e30;
}

// the cells held at the corrected spectra (wake)
void seastate_f::transfer_hold(lexer *p)
{
    IMALOOP
    JMALOOP
    (*whold)(i,j) = ptrans->whole(i+p->margin,j+p->jmargin) ? 1 : 0;

    patches_hold();
}

// the transfer function of the water level at the reference points (several files); at the start also the check of the
// level and of the depth of the FNPF run against those of this run
void seastate_f::transfer_level(lexer *p, ghostcell *pgc, bool ini)
{
    if(tlev.empty() && ptrans->ver<2)
    return;

    // Phase 51, coupled runs: the level of the host (the bed can have changed)
    double z = 0.0;
    for(size_t n=0; n<tref_i.size(); ++n)
    z += (coupled && !ini) ? p->wd + e->eta(tref_i[n],tref_j[n]) : e->bed(tref_i[n],tref_j[n]) + e->depth(tref_i[n],tref_j[n]);
    z = pgc->globalsum(z)/tref_n;

    if(!tlev.empty() && std::fabs(z-tzl)>1.0e-3)
    {
    size_t b = 1;
    while(b+1<tlev.size() && tlev[b]->zlev<z)
    ++b;
    const seastate_transfer &A = *tlev[b-1], &B = *tlev[b];
    const double a = std::min(std::max((z-A.zlev)/(B.zlev-A.zlev),0.0),1.0);
    ptrans->blend(A,B,a);
    patches_level(p,b,a);
    tzl = z;
    if(whold!=nullptr)
    transfer_hold(p);
    }

    if(!ini)
    {
        if(p->A718==4)
        return;
    const double z0 = tlev.empty() ? ptrans->zlev : tlev.front()->zlev, z1 = tlev.empty() ? ptrans->zlev : tlev.back()->zlev;
        if(!tzwarn && tzdm>0.0 && (z<z0-0.03*tzdm || z>z1+0.03*tzdm))
        {
        tzwarn = true;
            if(p->mpirank==0)
            cout<<endl<<"!!! SEASTATE A 718 3: at "<<tnew<<" s the water level at the reference points, "<<z<<" m, has left that of the FNPF run"
                <<(tlev.empty() ? "" : "s")<<" by more than 3 % of the mean depth: from here on K of "<<(z<z0 ? z0 : z1)
                <<" m (a further level as seastate-transfer-"<<(tlev.empty() ? 2 : int(tlev.size())+1)<<".r3k) !!!"<<endl<<endl;
        }
    return;
    }

    // the depth: mean of the box, the mean and the rms difference
    double q[4] = {0.0,0.0,0.0,0.0};
    SLICELOOP4
    if(e->wet(i,j)==1 && ptrans->depth(i+p->margin,j+p->jmargin)>0.0)
    {
    const double d = ptrans->depth(i+p->margin,j+p->jmargin), c = e->depth(i,j)-d;
    q[0] += 1.0;
    q[1] += d;
    q[2] += c;
    q[3] += c*c;
    }
    for(double &v : q)
    v = pgc->globalsum(v);

    tzdm = q[0]>0.0 ? q[1]/q[0] : 0.0;

    if(p->mpirank!=0 || !(q[0]>0.0) || p->A718==4)
    return;

    const double dm = q[1]/q[0], dc = q[2]/q[0], dr = std::sqrt(q[3]/q[0]), dz = z-ptrans->zlev;
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction (A 718 "<<p->A718<<"): water level at the reference points "<<z<<" m, of the FNPF run"<<(tlev.empty() ? " " : "s ");
    if(tlev.empty())
    cout<<ptrans->zlev;
    else
    for(size_t n=0; n<tlev.size(); ++n)
    cout<<(n>0 ? ", " : "")<<tlev[n]->zlev;
    cout<<" m; depth in the box "<<dm<<" m (FNPF), SEASTATE "<<(dc<0.0 ? "" : "+")<<dc<<" m, rms "<<dr<<" m"<<endl;
    if(std::fabs(dz)>0.03*dm)
    cout<<endl<<"!!! SEASTATE A 718 3: the water level differs by "<<dz<<" m from that of the FNPF run, more than 3 % of the mean depth:"
        <<" K of another water level (further levels as seastate-transfer-2.r3k ...), or another vertical datum (--level of fnpf_transfer.py) !!!"<<endl<<endl;
    else if(dr>0.15*dm)
    cout<<endl<<"!!! SEASTATE A 718 3: the depth in the box differs from that of the FNPF run by "<<dr<<" m (rms), more than 15 % of the mean"
        <<" depth: another bed, or the box in the wrong place (--origin, --rotation of fnpf_transfer.py) !!!"<<endl<<endl;
    cout.precision(pr);
}

void seastate_f::transfer(lexer *p, ghostcell *pgc)
{
    const seastate_grid &g = *e->grid;
    transfer_level(p,pgc,false);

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
    if(e->wet(i,j)==1 && ptrans->covers(i+p->margin,j+p->jmargin) && (tpat.empty() || pamr->level0_covered(i,j)==0))
    ptrans->loss_add(g,i+p->margin,j+p->jmargin,(p->XN[IP1]-p->XN[IP])*(p->YN[JP1]-p->YN[JP]),e->N->spec(i,j),tG->spec(i,j));
    const double lbox[4] = {-pgc->globalmax(-tbox[0]),-pgc->globalmax(-tbox[1]),pgc->globalmax(tbox[2]),pgc->globalmax(tbox[3])};
    patches_loss_add(ptrans->loss_sum,lbox);
    std::vector<double> lsum(ptrans->loss_sum.size());
    MPI_Allreduce(ptrans->loss_sum.data(),lsum.data(),int(lsum.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    ptrans->loss_sum.swap(lsum);
    ptrans->loss_finish(g);
    patches_loss_finish(ptrans->loss_sum,lbox);

    // the corrected waves around the box
    if(tW!=nullptr)
    wake(p,pgc);

    // the parameters of the cells from the corrected spectra
    seastate_param sp;
    double hm = 0.0, hs = 0.0;

    IMALOOP
    JMALOOP
    {
    (*HsN)(i,j) = e->Hs(i,j);

        if(e->wet(i,j)==1 && (tW!=nullptr || ptrans->covers(i+p->margin,j+p->jmargin)))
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

    patches_parameters(hm);
    hsmax  = pgc->globalmax(hm);
    hsmean = cells_active>0.0 ? pgc->globalsum(hs)/cells_active : 0.0;
}

// the companion solution in a cell next to the box: the cell a, b of the map t, its group velocities c and the spectrum N
// of the run
void seastate_f::edge_waves(const seastate_transfer &t, const std::vector<float> &Nin, const std::vector<double> &c0, int a0, int b0,
                            bool off, const float *c, const float *N, float *M) const
{
    const seastate_grid &g = *e->grid;
    std::vector<float> Ned;
    if(!off)
    t.waves(g,a0,b0,Ned);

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

void seastate_f::companion(lexer *p, ghostcell *pgc)
{
    const seastate_grid &g = *e->grid;
    std::vector<float> Nin(g.nbin);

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
    const bool off = ptrans->offshore(p->XP[IP],p->YP[JP]);
    const int gi = i+p->origin_i, gj = j+p->origin_j;
    const bool on = (p->A712_xm==2 && gi<4) || (p->A712_xp==2 && gi>=p->gknox-4) || (p->A712_ym==2 && gj<4) || (p->A712_yp==2 && gj>=p->gknoy-4);
        // A 718 4: the box is the domain, and at a side with zero gradient the coast goes on beyond it, for K as well. The run
        // has the waves there, turned and broken on the way: the share of them that K covers. At the other sides K has the
        // incident waves, and what the run lacks of them (no waves come in through an open side) is taken off in E/G
        if(p->A718==4 && on && !off)
        {
        const float *N = e->N->spec(i,j);
        float *M = tG->spec(i,j);
            for(int l=0; l<g.nsig; ++l)
            for(int m=0; m<g.ndir; ++m)
            M[g.bin(l,m)] = float(ptrans->share[l]*double(N[g.bin(l,m)]));
        continue;
        }
    edge_waves(*ptrans,Nin,c0,i+p->margin,j+p->jmargin,off,e->cg->spec(i,j),e->N->spec(i,j),tG->spec(i,j));
    }
    patches_edges(Nin,c0);

    // the transport of the run on the companion field (the spectra swapped), until its Hs settles
    second_begin(p,pgc,0);

    // K of SEASTATE itself holds the breaking and the friction, so this solution has them too
    if(p->A718==4)
    transfer_losses(p,pgc);

    std::vector<double> h0(size_t(p->knox)*p->knoy,0.0), q0, q1;
    const double floor = std::max(0.04*std::sqrt(ptrans->mk),1.0e-6);
    double c = 1.0;
    int it = 0;
        for(it=0; it<60 && c>1.0e-5; ++it)
        {
        second_iterate(p,pgc,0,nullptr,0.0,Nin);
        c = 0.0;
            SLICELOOP4
            if((*thold)(i,j)==0 && e->wet(i,j)==1)
            {
            const double h = seastate_param::hs(g,tG->spec(i,j));
            double &o = h0[size_t(i)*p->knoy+j];
            c = std::max(c,std::fabs(h-o)/std::max(h,floor));
            o = h;
            }

        q1.clear();
        patches_hs(0,q1);
        q0.resize(q1.size(),0.0);
            for(size_t n=0; n<q1.size(); ++n)
            c = std::max(c,std::fabs(q1[n]-q0[n])/std::max(q1[n],floor));
        q0.swap(q1);
        c = pgc->globalmax(c);
        }
    second_end(p,pgc,0);
    ptsolv->loss_field(nullptr,0);
    tit = it;
}

// the waves around the box: the solution of the run with the cells of the box held at the corrected spectra
void seastate_f::wake(lexer *p, ghostcell *pgc)
{
    const seastate_grid &g = *e->grid;
    const bool stationary = (p->A700==2);
    const int nth = psolv->thread_count();
    const bool first = !wset;

    // nonstationary: the old time level of this solution, with the corrected spectra of the last step in the box
    if(!stationary && !first && tW0!=nullptr)
    {
    tW0->copy_from(*tW,nth);
    patches_old();
    }

    if(stationary || first)
    tW->copy_from(*e->N,nth);
    wset = true;

    seastate_store *W = tW;
    tW = nullptr;                   // spectrum(): the box alone
        IMALOOP
        JMALOOP
        if((*whold)(i,j)==1 && e->wet(i,j)==1 && W->spec(i,j)!=nullptr)
        {
        const float *N = spectrum(p,i,j);
        std::copy(N,N+g.nbin,W->spec(i,j));
        }
    tW = W;
    patches_held(stationary || first);
    wit_w = 0;

    // at the start of the run: no step yet
    if(p->count==0 || !(ptrans->mk>0.0))
    return;

    const double rdt = stationary ? ((psrc!=nullptr && psrc->param().komen && (p->A783==1 || p->A767==1)) ? 1.0/p->A706 : 0.0) : 1.0/dtw;
    second_begin(p,pgc,1);

    std::vector<double> h0, q0, q1;
        if(stationary)
        {
        h0.assign(size_t(p->knox)*p->knoy,0.0);
            SLICELOOP4
            if(e->wet(i,j)==1)
            h0[size_t(i)*p->knoy+j] = seastate_param::hs(g,tW->spec(i,j));
        patches_hs(1,q0);
        }

        for(int it=0; it<iter_max; ++it)
        {
        second_iterate(p,pgc,1,stationary ? nullptr : tW0,rdt,Nb);
        ++wit_w;
            if(!stationary)
            continue;

        // as the stationary iteration of the run (transport)
        double hmax = 0.0, c = 0.0, nok = 0.0, nall = 0.0;
        std::vector<double> h(h0.size(),0.0);
            SLICELOOP4
            if(e->wet(i,j)==1)
            {
            h[size_t(i)*p->knoy+j] = seastate_param::hs(g,tW->spec(i,j));
            hmax = std::max(hmax,h[size_t(i)*p->knoy+j]);
            }
        q1.clear();
        patches_hs(1,q1);
            for(double v : q1)
            hmax = std::max(hmax,v);
        const double floor = std::max(0.01*pgc->globalmax(hmax),1.0e-6);
            for(size_t n=0; n<q1.size(); ++n)
            {
            const double d = std::fabs(q1[n]-q0[n])/std::max(q1[n],floor);
            c = std::max(c,d);
            nall += 1.0;
            if(d<p->A708)
            nok += 1.0;
            }
        q0.swap(q1);
            SLICELOOP4
            if(e->wet(i,j)==1 && (*whold)(i,j)==0 && (tpat.empty() || pamr->level0_covered(i,j)==0))
            {
            const size_t n = size_t(i)*p->knoy+j;
            const double d = std::fabs(h[n]-h0[n])/std::max(h[n],floor);
            c = std::max(c,d);
            nall += 1.0;
            if(d<p->A708)
            nok += 1.0;
            }
        h0.swap(h);
        c = pgc->globalmax(c);
        nok = pgc->globalsum(nok);
        nall = pgc->globalsum(nall);
        if(c<p->A708 || (p->A709<100.0 && 100.0*nok>=p->A709*nall))
        break;
        }

    second_end(p,pgc,1);
}

// the spectrum of the cell as SEASTATE gives it out; the pointer holds until the next call
const float *seastate_f::spectrum(lexer *p, int ii, int jj)
{
    const float *N = e->N->spec(ii,jj);

    if(ptrans==nullptr || N==nullptr || e->wet(ii,jj)!=1)
    return N;

    const float *W = tW!=nullptr ? tW->spec(ii,jj) : N;

    if(!ptrans->covers(ii+p->margin,jj+p->jmargin))
    return W;

    // the limit by breaking. With A 718 4 K holds the breaking itself, and gamma d would cut the inner surf zone of a beach, where
    // Hs of SEASTATE goes on to Hrms = gamma d: there as high as the waves of the run
    double lim = p->A740==1 ? p->A741_gamma*e->depth(ii,jj) : 0.0;
    if(p->A718==4 && lim>0.0)
    lim = std::max(lim,std::min(std::sqrt(2.0)*lim,seastate_param::hs(*e->grid,N)));
    ptrans->merge(*e->grid,ii+p->margin,jj+p->jmargin,N,tG->spec(ii,jj),W,lim,tspec);
    return tspec.data();
}

bool seastate_f::transferred(lexer *p, int ii, int jj) const
{
    return ptrans!=nullptr && ptrans->covers(ii+p->margin,jj+p->jmargin);
}

// a cell that the host dries loses the spectra of the two further solutions as well
void seastate_f::transfer_dry(int ii, int jj)
{
    for(seastate_store *s : {tG,tW,tW0})
    if(s!=nullptr && s->spec(ii,jj)!=nullptr)
    std::fill(s->spec(ii,jj),s->spec(ii,jj)+e->grid->nbin,0.0f);
}

// at the end of the run: the share of the incident energy that the transfer function covers
void seastate_f::transfer_report(lexer *p)
{
    if(p->mpirank!=0 || !(ptrans->mt>0.0))
    return;

    const double share = ptrans->mk/ptrans->mt;
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction (A 718 "<<p->A718<<"): Hs "<<4.0*std::sqrt(ptrans->mt)<<" m at the reference points, "<<100.0*share
        <<" % of the energy in the band and the directions of the transfer function (the rest is without it); the companion solution in the box: "
        <<tit<<" iterations in the last step";
    if(msn>1)
    cout<<"; solved "<<msn<<" times, "<<msagain<<" times one of these again";
    if(tW!=nullptr)
    cout<<"; the waves around the box: "<<wit_w<<" iterations";
    cout<<endl;

    if(ptrans->hsmax>0.0 && 4.0*std::sqrt(ptrans->mt)>ptrans->hsmax)
    cout<<endl<<"!!! SEASTATE A 718 3: Hs "<<4.0*std::sqrt(ptrans->mt)<<" m at the reference points is above "<<ptrans->hsmax<<" m, up to which the linear"
        <<" transfer function is taken as valid: the waves break over a shoal in front of a focus, K overestimates the focus behind it."
        <<" A 718 0 or 1 did better there (validation 91) !!!"<<endl<<endl;
    cout.precision(pr);
}
