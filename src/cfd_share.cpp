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

#include"cfd_share.h"
#include"cfd_device.h"
#include"host_threads.h"
#include"lexer.h"
#include<climits>
#include<cmath>
#include<cstdlib>
#include<iostream>
#include<algorithm>

namespace
{
long flaggen = 0;

struct shared_field
{
    const double *V = nullptr;
    cfd_device *root = nullptr;
    long at = 0;
    int step = -1;
};

shared_field field_at[cfd_share::N];
const char *field_name[cfd_share::N] = {"level set","pressure","viscosity","eddy viscosity","level set before"};
}

int cfd_share_mode()
{
    static const int m = [](){const char *e=getenv("REEF3D_CFD_DEVICE_SHARE"); return e!=nullptr ? atoi(e) : 1;}();
    return m;
}

void cfd_share_complain(const char *what)
{
    static int said = 0;

    if(++said<=20)
    std::cout<<"N 60 SHARE CHECK FAILED: "<<what<<std::endl;
}

void cfd_flags_touched()
{
    ++flaggen;
}

bool cfd_flags_same(const std::vector<int> &kept, const int *flag, size_t n, long &gen, bool last)
{
    if(kept.size()!=n)
    {
        if(last)
        gen = flaggen;
        else
        gen = -1;

    return false;
    }

    const bool known = (gen==flaggen);

    if(known && cfd_share_mode()==1)
    return true;

    const bool same = host_same(kept.data(),flag,n*sizeof(int));

    if(known && !same && cfd_share_mode()==2)
    cfd_share_complain("a flag has changed without cfd_flags_touched()");

    // (different: the caller copies all arrays of the group)
    if(!same || last)
    gen = flaggen;

    return same;
}

bool cfd_geometry_fixed(lexer *p)
{
    return cfd_share_mode()>0 && p->N60>0 && p->M10==1 && p->count>2 && p->G1==0 && p->amr_patch==0 && p->X10==0 && p->S10==0
        && p->Z10==0 && p->Z30==0 && p->Z40==0 && p->W140==0 && p->S200==0 && p->E10==0 && p->A380==0 && p->F81==0;
}

void cfd_share::give(int what, const double *V, cfd_device *dev, long off, int step)
{
    field_at[what].V = nullptr;

    if(cfd_share_mode()==0 || dev==nullptr || dev->root()==dev)
    return;

    field_at[what].V = V;
    field_at[what].root = dev->root();
    field_at[what].at = dev->view_base() + off;
    field_at[what].step = step;
}

void cfd_share::drop(int what)
{
    field_at[what].V = nullptr;
}

void cfd_share::patch(int what, const std::vector<int> &list)
{
    const shared_field &f = field_at[what];

    if(f.V!=nullptr && list.size()>0)
    f.root->put_list(f.at,list.data(),long(list.size()),f.V);
}

bool cfd_share::take(int what, const double *V, cfd_device *dev, long n, int step, long &off)
{
    const shared_field &f = field_at[what];

    if(f.V==nullptr || f.V!=V || dev==nullptr || dev->root()!=f.root || dev->root()==dev || (f.step>=0 && f.step!=step))
    return false;

    // (the kernels count in int, some from the start of the view and some from that of the device)
    if(f.at+n>=long(INT_MAX) || dev->view_base()>=long(INT_MAX))
    return false;

    off = f.at - dev->view_base();

    if(cfd_share_mode()==2)
    compare(field_name[what],V,f.root,f.at,n,step);

    return true;
}

void cfd_share::compare(const char *name, const double *V, cfd_device *root, long at, long n, int step)
{
    std::vector<double> w(size_t(n),0.0);
    root->get(at,w.data(),n);

    const bool single = root->precision()==1;
    long bad = 0, first = -1;
    double worst = 0.0;

    for(long q=0; q<n; ++q)
    {
    const double x = single ? double(float(V[q])) : V[q];

        if(!(x==w[size_t(q)]))
        {
        ++bad;
        if(first<0)
        first = q;
        worst = std::max(worst,std::fabs(x-w[size_t(q)]));
        }
    }

    if(bad>0)
    {
    static int said = 0;
    if(++said<=20)
    std::cout<<"N 60 SHARE CHECK FAILED: the "<<name<<" on the device is not that of the host in "<<bad<<" entries, the first "
             <<first<<", the largest difference "<<worst<<" (step "<<step<<")"<<std::endl;
    }
}

namespace
{
const double *box_fb = nullptr;     // the level set the boxes belong to
bool box_good = false, box_hull = false;
int box_c[6] = {0,0,0,0,0,0}, box_h[6] = {0,0,0,0,0,0};

bool box_empty(const int *b)
{
    return b[1]<=b[0] || b[3]<=b[2] || b[5]<=b[4];
}
}

void cfd_body_box::moved(const double *fb, const int *c, const int *now)
{
    if(fb!=box_fb)
    drop();

    box_fb = fb;
    const bool none = box_empty(box_c);

    for(int d=0; d<3; ++d)
    {
        box_c[2*d]   = none ? c[2*d]   : std::min(box_c[2*d],c[2*d]);
        box_c[2*d+1] = none ? c[2*d+1] : std::max(box_c[2*d+1],c[2*d+1]);
    }

    std::copy(now,now+6,box_h);
    box_hull = true;
}

void cfd_body_box::done()
{
    box_good = box_fb!=nullptr;
    std::fill(box_c,box_c+6,0);
}

void cfd_body_box::drop()
{
    box_fb = nullptr;
    box_good = box_hull = false;
    std::fill(box_c,box_c+6,0);
}

bool cfd_body_box::changed(const double *fb, int *b)
{
    if(!box_good || fb!=box_fb)
    return false;

    std::copy(box_c,box_c+6,b);
    return true;
}

bool cfd_body_box::hull(const double *fb, int *b)
{
    if(!box_hull || fb!=box_fb)
    return false;

    std::copy(box_h,box_h+6,b);
    return true;
}
