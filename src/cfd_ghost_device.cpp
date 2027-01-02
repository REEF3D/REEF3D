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

#include"cfd_ghost_device.h"
#include"lexer.h"
#include"cfd_share.h"
#include"ghostcell.h"
#include"field4.h"
#include"fdm.h"
#include"cfd_rowloop.h"
#include"host_threads.h"
#include<array>
#include<cmath>
#include<map>

static void cfd_item(std::vector<unsigned char> &v, long cell, int type)
{
    for(int b=0; b<4; ++b)
    v.push_back((unsigned char)((cell>>(8*b))&255));

    v.push_back((unsigned char)(type&255));
    v.push_back((unsigned char)((type>>8)&255));
}

bool cfd_ghost_map::build(lexer *p, ghostcell *pgc, int c, int gcv)
{
    item.clear();
    table.clear();
    set.clear();
    n = 0;

    const long ncell = long(p->imax)*p->jmax*p->kmax;
    const long si = long(p->jmax)*p->kmax, sj = p->kmax;
    int **gcb = (c==0) ? p->gcb1 : ((c==1) ? p->gcb2 : (c==2 ? p->gcb3 : p->gcb4));
    double *gcd = (c==0) ? p->gcd1 : ((c==1) ? p->gcd2 : (c==2 ? p->gcd3 : p->gcd4));
    const int count = (c==0) ? p->gcb1_count : ((c==1) ? p->gcb2_count : (c==2 ? p->gcb3_count : p->gcb4_count));

    struct face {long q; long s; int mask; std::array<double,9> w;};
    std::vector<face> f;
    std::vector<int> owner(size_t(ncell),-1);
    field4 x(p);

    std::fill(x.V,x.V+ncell,0.0);

    for(int m=0; m<count; ++m)
    {
        const int cs = gcb[m][3];

        if(cs<1 || cs>6 || ((cs==2 || cs==3) && p->j_dir!=1))
        continue;

        const int bc = gcb[m][4];
        const int lab = (c==0) ? pgc->gceval1(p,gcv,bc,cs) : ((c==1) ? pgc->gceval2(p,gcv,bc,cs)
                                  : (c==2 ? pgc->gceval3(p,gcv,bc,cs) : pgc->gceval4(p,gcv,bc,cs)));

        if(lab==0)
        continue;

        // the walls and zero gradients: ghostcell::gcdistro1, gcdistro4
        if((c<3 && lab!=1 && lab!=2 && lab!=4 && lab!=5) || (c==3 && lab!=3 && lab!=4 && lab!=5))
        return false;

        const long q = (long(gcb[m][0])-p->imin)*si + (long(gcb[m][1])-p->jmin)*sj + gcb[m][2]-p->kmin;
        const long s = (cs==1) ? -si : ((cs==4) ? si : ((cs==2) ? sj : ((cs==3) ? -sj : (cs==5 ? -1 : 1))));

        if(q-3*std::labs(s)<0 || q+3*std::labs(s)>=ncell)
        return false;

        face e;
        e.q = q;
        e.s = s;
        e.mask = 7;

        // value -1: nothing but zeros in the cells, what the face gives for them must be 0
        for(int l=-1; l<3; ++l)
        {
            if(l>=0)
            x.V[q-l*s] = 1.0;

            for(int g=1; g<=3; ++g)
            x.V[q+g*s] = 0.0;

            if(c==0)
            pgc->gcdistro1(p,x,gcb[m][0],gcb[m][1],gcb[m][2],gcb[m][5],gcd[m],gcv,bc,cs);
            if(c==1)
            pgc->gcdistro2(p,x,gcb[m][0],gcb[m][1],gcb[m][2],gcb[m][5],gcd[m],gcv,bc,cs);
            if(c==2)
            pgc->gcdistro3(p,x,gcb[m][0],gcb[m][1],gcb[m][2],gcb[m][5],gcd[m],gcv,bc,cs);

            if(c==3)
            pgc->gcdistro4(p,x,gcb[m][0],gcb[m][1],gcb[m][2],gcb[m][5],gcd[m],gcv,bc,cs);

            for(int g=1; g<=3; ++g)
            {
            const double v = x.V[q+g*s];
            x.V[q+g*s] = 0.0;

            if(l<0 && v!=0.0)
            return false;

            if(l>=0)
            e.w[(g-1)*3+l] = v;
            }

            if(l>=0)
            x.V[q-l*s] = 0.0;
        }

        // a ghost cell of an earlier face: the later one sets it
        for(int g=1; g<=3; ++g)
        {
            int &o = owner[size_t(q+g*s)];

            if(o>=0)
            f[size_t(o/4)].mask &= ~(1<<(o%4));

            o = int(f.size())*4 + g-1;
        }

        f.push_back(e);

        if(f.size()>=size_t(1)<<28)
        return false;
    }

    // the cells the faces read are none they set
    for(const face &e : f)
    for(int l=0; l<3; ++l)
    if((e.w[l]!=0.0 || e.w[3+l]!=0.0 || e.w[6+l]!=0.0) && owner[size_t(e.q-l*e.s)]>=0)
    return false;

    std::map<std::array<double,11>,int> types;

    for(const face &e : f)
    if(e.mask!=0)
    {
        std::array<double,11> key;
        key[0] = double(e.s);
        key[1] = double(e.mask);
        for(int l=0; l<9; ++l)
        key[2+l] = e.w[l];

        auto it = types.find(key);

        if(it==types.end())
        {
            if(types.size()>=TMAX)
            return false;

            it = types.emplace(key,int(types.size())).first;
            table.insert(table.end(),key.begin(),key.end());
            table.resize(types.size()*TYPE,0.0);
        }

        cfd_item(item,e.q,it->second);
        ++n;
    }

    for(long m=0; m<ncell; ++m)
    if(owner[size_t(m)]>=0)
    set.push_back(int(m));

    // against the host on random numbers, all cells
    field4 y(p);
    unsigned long long r = 88172645463325252ull;

    for(long m=0; m<ncell; ++m)
    {
    r ^= r<<13; r ^= r>>7; r ^= r<<17;
    x.V[m] = y.V[m] = double(r>>12)/4503599627370496.0 - 0.5;
    }

    std::vector<double> z(x.V,x.V+ncell);

    // without the edges between two sides (Y 40): the host sets those once the velocities are back
    const int y40 = p->Y40;
    p->Y40 = 0;

    if(c==0) pgc->start1(p,y,gcv);
    if(c==1) pgc->start2(p,y,gcv);
    if(c==2) pgc->start3(p,y,gcv);
    if(c==3) pgc->start4(p,y,gcv);

    p->Y40 = y40;

    for(const face &e : f)
    for(int g=0; g<3; ++g)
    if((e.mask>>g)&1)
    z[size_t(e.q+(g+1)*e.s)] = e.w[g*3+2]*x.V[e.q-2*e.s] + e.w[g*3+1]*x.V[e.q-e.s] + e.w[g*3]*x.V[e.q];

    for(long m=0; m<ncell; ++m)
    if(!(std::fabs(z[size_t(m)]-y.V[m])<1.0e-10))
    return false;

    return true;
}

bool cfd_wall_list::add(long cell, double den, int other, int side)
{
    // the walls of a grid share few values
    int t = -1;

    for(size_t l=table.size()/TYPE; l-->0 && t<0;)
    if(table[TYPE*l]==den && table[TYPE*l+1]==double(other) && table[TYPE*l+2]==double(side))
    t = int(l);

    if(t<0)
    {
        if(table.size()>=size_t(TYPE)*TMAX || !(den>0.0))
        return false;

        t = int(table.size()/TYPE);
        table.push_back(den);
        table.push_back(double(other));
        table.push_back(double(side));
    }

    cells.push_back(cell);
    types.push_back(t);
    return true;
}

bool cfd_wall_list::finish(long ncell)
{
    // the pass of a face: how many faces of its cell came before it
    // (the counts are 0 again at the end: the list of a moving body is made at every step)
    static std::vector<unsigned char> seen;
    std::vector<unsigned char> at(cells.size());
    seen.resize(size_t(ncell),0);
    int np = 0;

    for(size_t m=0; m<cells.size(); ++m)
    {
        at[m] = seen[size_t(cells[m])]++;
        np = MAX(np,int(at[m])+1);
    }

    for(const long q : cells)
    seen[size_t(q)] = 0;

    item.clear();
    pass.assign(1,0);
    n = 0;

    for(int l=0; l<np; ++l)
    {
        for(size_t m=0; m<cells.size(); ++m)
        if(at[m]==l)
        {
        cfd_item(item,cells[m],types[m]);
        ++n;
        }

        pass.push_back(n);
    }

    cells.clear();
    types.clear();
    return true;
}

namespace
{
struct host_ghosts
{
    bool ok = false;
    std::vector<int> flag;
    int count = -1, step = -1;
    long gen = -1;
    cfd_ghost_map M;
};
}

void cfd_host_start(lexer *p, ghostcell *pgc, field &f, int gcv, int c, const char *mark, char what)
{
    static std::map<std::pair<int,int>,host_ghosts> maps;
    static const lexer *owner = nullptr;

    auto host = [&]()
    {
        if(c==0) pgc->start1(p,f,gcv);
        if(c==1) pgc->start2(p,f,gcv);
        if(c==2) pgc->start3(p,f,gcv);
        if(c==3) pgc->start4(p,f,gcv);
    };

    if(!host_par_on() || p->M10>1 || p->G1>0 || p->amr_patch!=0 || (p->X10>0 && p->G505!=0) || p->S10>0 || p->Z10>0 || p->Z30>0 || p->Z40>0
       || p->periodic1>0 || p->periodic2>0 || p->periodic3>0 || (owner!=nullptr && owner!=p))
    {
    host();
    return;
    }

    owner = p;
    host_ghosts &h = maps[std::make_pair(c,gcv)];
    const long ncell = long(p->imax)*p->jmax*p->kmax;
    const int count = c==0 ? p->gcb1_count : (c==1 ? p->gcb2_count : (c==2 ? p->gcb3_count : p->gcb4_count));

    if(h.step!=p->count || h.count!=count)
    {
        if(!cfd_flags_same(h.flag,p->flag4,size_t(ncell),h.gen) || h.count!=count)
        {
        h.flag.assign(p->flag4,p->flag4+ncell);
        h.count = count;
        h.ok = h.M.build(p,pgc,c,gcv);
        }

        h.step = p->count;
    }

    if(!h.ok)
    {
    host();
    return;
    }

    const double t0 = pgc->timer();
    const unsigned char *B = h.M.item.data();
    const double *T = h.M.table.data();
    double *V = f.V;

    host_range(h.M.n,[&](long m0, long m1)
    {
        for(long m=m0; m<m1; ++m)
        {
        const unsigned char *b = B + 6*m;
        const long q = long(b[0]) + 256*(long(b[1]) + 256*(long(b[2]) + 256*long(b[3])));
        const double *t = T + long(cfd_ghost_map::TYPE)*(b[4] + 256*b[5]);
        const long s = long(t[0]);
        const int mask = int(t[1]);

        if(mark!=nullptr && mark[q]!=what && mark[q-s]!=what && mark[q-2*s]!=what)
        continue;

        const double x0 = V[q], x1 = V[q-s], x2 = V[q-2*s];

        for(int g=0; g<3; ++g)
        if((mask>>g)&1)
        V[q+(g+1)*s] = t[2+3*g+2]*x2 + t[2+3*g+1]*x1 + t[2+3*g]*x0;
        }
    });

    p->gctime += pgc->timer()-t0;

    // the edges between two sides
    if(p->Y40==1 || p->Y40==3)
    {
        if(c==0) pgc->dgcpol(p,f,p->dgc1,p->dgc1_count);
        if(c==1) pgc->dgcpol(p,f,p->dgc2,p->dgc2_count);
        if(c==2) pgc->dgcpol(p,f,p->dgc3,p->dgc3_count);
        if(c==3) pgc->dgcpol(p,f,p->dgc4,p->dgc4_count);
    }
}

void cfd_host_start4(lexer *p, ghostcell *pgc, field &f, int gcv)
{
    cfd_host_start(p,pgc,f,gcv,3);
}

void cfd_waterlevel(lexer *p, fdm *a)
{
    const cfd_rows R(p,3);
    const double *phi = a->phi.V, *zp = p->ZP+p->marge, *dzp = p->DZP+p->marge;

    R.columns_par([&](int ic, int jc, long q)
    {
        double z = -1e20;

        for(int kc=0; kc<R.nk; ++kc)
        if(R.flag[q+kc]>0 && phi[q+kc]>=0.0 && phi[q+kc+1]<0.0)
        z = MAX(z,-(phi[q+kc]*dzp[kc])/(phi[q+kc+1]-phi[q+kc]) + zp[kc]);

        const int m = (ic-p->imin)*p->jmax + jc-p->jmin;
        a->WL.V[m] = z - a->bed.V[m];
        a->WL.V[m] = MAX(0.0001,a->WL.V[m]);
    });
}
