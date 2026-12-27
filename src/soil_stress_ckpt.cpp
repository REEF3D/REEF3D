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

#include"soil_stress.h"
#include"lexer.h"
#include"ghostcell.h"
#include"reefckpt.h"

using namespace std;

// the checkpoints of the soil (P 48, I 45), on any decomposition: its arrays with their halo in the layout of
// a cell field (CFD; NHFLOW: the layers of the soil as slices), the scalars of the time stepping and the
// output; the factors of the preconditioner are made again (with the a0, c0 of the run that wrote them)

void soil_stress::arrays(std::vector<std::pair<std::string,double*> > &v)
{
    v.clear();
    const char *blk[4] = {"ux","uy","uz","p"};
    for(int c=0;c<4;++c)
    {
        v.push_back({string("soil_X_")+blk[c],X.data()+size_t(c)*N});
        v.push_back({string("soil_Xn_")+blk[c],Xn.data()+size_t(c)*N});
        v.push_back({string("soil_Xnn_")+blk[c],Xnn.data()+size_t(c)*N});
    }
    v.push_back({"soil_pb",pb.data()});
    v.push_back({"soil_pref",pref.data()});
    v.push_back({"soil_stor",stor.data()});
    v.push_back({"soil_ctype",ctype.data()});
    for(int c=0;c<3;++c)
    v.push_back({string("soil_kind")+char('0'+c),kind[c].data()});
    if(residual)
    {
        v.push_back({"soil_pr",pr.data()});
        v.push_back({"soil_tauwin",tauwin.data()});
        v.push_back({"soil_tauamp",tauamp.data()});
    }
}

void soil_stress::ckpt_write(reefckpt &ck)
{
    // the factors: their region and a0, c0
    double fa0=0.0, fc0=0.0;
    bool have=false;
    vector<double> fct;
    factor_state(fa0,fc0,have,fct);

    vector<double> sv = {active?1.0:0.0, t_last, dt_old, double(nsolve), double(nsteps), printtime, double(printcount),
                         double(iter_max), win_t0, have?1.0:0.0, fa0, fc0};
    ck.blob("soil",sv);

    vector<pair<string,double*> > v;
    arrays(v);
    if(have)
    v.push_back({"soil_ctype_f",fct.data()});

    if(!layer)
    {
        vector<double> tmp(size_t(p->imax)*p->jmax*p->kmax,0.0);
        for(auto &e : v)
        {
            std::fill(tmp.begin(),tmp.end(),0.0);
            for(int i=-1;i<=knox;++i)
            for(int j=-1;j<=knoy;++j)
            for(int k=-1;k<=knoz;++k)
            tmp[size_t(i-p->imin)*p->jmax*p->kmax + size_t(j-p->jmin)*p->kmax + (k-p->kmin)] = e.second[id(i,j,k)];
            ck.put_C(e.first,tmp.data());
        }
    }
    else
    {
        vector<double> tmp(size_t(p->imax)*p->jmax,0.0);
        for(auto &e : v)
        for(int k=-1;k<=knoz;++k)
        {
            std::fill(tmp.begin(),tmp.end(),0.0);
            for(int i=-1;i<=knox;++i)
            for(int j=-1;j<=knoy;++j)
            tmp[size_t(i-p->imin)*p->jmax + (j-p->jmin)] = e.second[id(i,j,k)];
            ck.put_S(e.first+"_"+to_string(k),tmp.data());
        }
    }

    vector<double> bf(size_t(p->imax)*p->jmax,1.0);
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    bf[size_t(i-p->imin)*p->jmax + (j-p->jmin)] = bedfac[col(i,j)];
    ck.put_S("soil_bedfac",bf.data());
}

bool soil_stress::ckpt_read(reefckpt &ck)
{
    if(!ck.has("soil"))
    return false;

    const vector<double> sv = ck.get_blob("soil");
    if(sv.size()<12)
    return false;

    active = sv[0]>0.5;
    t_last = sv[1];
    dt_old = sv[2];
    nsolve = int(sv[3]);
    nsteps = int(sv[4]);
    printtime = sv[5];
    printcount = int(sv[6]);
    iter_max = int(sv[7]);
    win_t0 = sv[8];
    ck_fac = sv[9]>0.5;
    ck_a0f = sv[10];
    ck_c0f = sv[11];
    ck_ctype.assign(N,0.0);

    vector<pair<string,double*> > v;
    arrays(v);
    if(ck_fac)
    v.push_back({"soil_ctype_f",ck_ctype.data()});

    bool ok = true;
    if(!layer)
    {
        vector<double> tmp(size_t(p->imax)*p->jmax*p->kmax,0.0);
        for(auto &e : v)
        {
            if(!ck.has(e.first) || !ck.get_C(e.first,tmp.data()))
            {
                ok = false;
                continue;
            }
            for(int i=-1;i<=knox;++i)
            for(int j=-1;j<=knoy;++j)
            for(int k=-1;k<=knoz;++k)
            e.second[id(i,j,k)] = tmp[size_t(i-p->imin)*p->jmax*p->kmax + size_t(j-p->jmin)*p->kmax + (k-p->kmin)];
        }
    }
    else
    {
        vector<double> tmp(size_t(p->imax)*p->jmax,0.0);
        for(auto &e : v)
        for(int k=-1;k<=knoz;++k)
        {
            const string n = e.first+"_"+to_string(k);
            if(!ck.has(n) || !ck.get_S(n,tmp.data()))
            {
                ok = false;
                continue;
            }
            for(int i=-1;i<=knox;++i)
            for(int j=-1;j<=knoy;++j)
            e.second[id(i,j,k)] = tmp[size_t(i-p->imin)*p->jmax + (j-p->jmin)];
        }
    }

    vector<double> bf(size_t(p->imax)*p->jmax,1.0);
    if(ck.has("soil_bedfac") && ck.get_S("soil_bedfac",bf.data()))
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    bedfac[col(i,j)] = bf[size_t(i-p->imin)*p->jmax + (j-p->jmin)];

    // the owned unknowns of the region of the checkpoint (the next step classifies again)
    for(int c=0;c<4;++c)
    own[c].clear();
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    {
        const int q = id(i,j,k);
        for(int c=0;c<3;++c)
        if(int(kind[c][q])==UNK)
        own[c].push_back(q);
        if(int(ctype[q])==SOIL)
        own[3].push_back(q);
    }

    if(active)
    open_probes(p);

    return ok;
}
