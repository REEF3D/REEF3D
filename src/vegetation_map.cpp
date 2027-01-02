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

#include"vegetation_map.h"
#include"lexer.h"
#include"ghostcell.h"
#include<algorithm>
#include<fstream>
#include<iostream>
#include<sstream>

using namespace std;

vegetation_map::vegetation_map(lexer *p, ghostcell *pgc)
{
    ifstream in("vegetation.dat");
    string ln, key;
    patch *s = nullptr;
    int nl = 0;

    auto stop = [&](const string &m)
    {
        if(p->mpirank==0)
        cout<<endl<<"!!! vegetation (A 239 1): "<<m<<" !!!"<<endl<<endl;

        pgc->final(true);
        exit(1);
    };

    auto bad = [&](const string &m) {stop("vegetation.dat line "+to_string(nl)+": "+m);};

    if(!in)
    stop("no file vegetation.dat");

    while(getline(in,ln))
    {
        ++nl;
        ln = ln.substr(0,ln.find('#'));
        istringstream l(ln);

        if(!(l>>key))
        continue;

        vector<string> w;
        for(string q; l>>q;)
        w.push_back(q);

        auto num = [&](size_t k)
        {
            if(k>=w.size())
            bad("'"+key+"' needs more values");

            size_t used = 0;
            double v = 0.0;
            try {v = stod(w[k],&used);} catch(...) {used = 0;}

            if(used!=w[k].size())
            bad("'"+w[k]+"' is not a number");
            return v;
        };

        if(s==nullptr)
        {
            if(key!="patch" || w.empty())
            bad("a patch starts with 'patch NAME'");

            pt.emplace_back();
            s = &pt.back();
            s->name = w[0];
            continue;
        }

        if(key=="end")
        {
            if(s->x.empty() && !s->ras)
            bad(s->name+" has no area (polygon, box or raster)");

            if(s->ras && s->m<0.0)
            s->m = 1.0;

            if(s->h<=0.0 || s->D<=0.0 || s->m<0.0 || s->cd<0.0)
            bad(s->name+" needs height, diameter and density");

            s = nullptr;
        }
        else if(key=="polygon")
        {
            if(w.size()<6 || w.size()%2!=0)
            bad("polygon x1 y1 x2 y2 x3 y3 ...");

            for(size_t k=0; k<w.size(); k+=2)
            {
            s->x.push_back(num(k));
            s->y.push_back(num(k+1));
            }
        }
        else if(key=="box")
        {
            const double x1 = min(num(0),num(1)), x2 = max(num(0),num(1)), y1 = min(num(2),num(3)), y2 = max(num(2),num(3));
            s->x = {x1,x2,x2,x1};
            s->y = {y1,y1,y2,y2};
        }
        else if(key=="raster")
        {
            string err;

            if(w.empty() || !s->r.read(w[0],err))
            bad(w.empty() ? "raster needs a file" : err);

            s->ras = true;
        }
        else if(key=="height") s->h = num(0);
        else if(key=="diameter") s->D = num(0);
        else if(key=="density") s->m = num(0);
        else if(key=="cd") s->cd = num(0);
        else if(key=="waves") s->waves = true;
        else bad("unknown keyword '"+key+"' for "+s->name);
    }

    if(s!=nullptr)
    bad(s->name+" has no end");

    if(pt.empty())
    stop("vegetation.dat has no patch");
}

const vegetation_map::patch* vegetation_map::at(double x, double y, double &m) const
{
    for(size_t n=pt.size(); n-->0;)
    {
        const patch &q = pt[n];
        m = q.m;

        if(q.ras)
        {
            double v;

            if(!q.r.at(x,y,v) || v<=0.0)
            continue;

            m *= v;

            if(q.x.empty())
            return &q;
        }

        // crossing number
        bool in = false;

        for(size_t a=0, b=q.x.size()-1; a<q.x.size(); b=a++)
        if((q.y[a]>y)!=(q.y[b]>y) && x < (q.x[b]-q.x[a])*(y-q.y[a])/(q.y[b]-q.y[a]) + q.x[a])
        in = !in;

        if(in)
        return &q;
    }

    return nullptr;
}

bool vegetation_map::cell(lexer *p, int ii, int jj, double &K, double &hv, bool &plain) const
{
    const int M = p->geo_curv==1 ? 1 : 8, My = p->j_dir==1 ? M : 1;
    double wK = 0.0, wh = 0.0, wp = 0.0;

    for(int a=0; a<M; ++a)
    for(int c=0; c<My; ++c)
    {
        double x, y, m;

        if(p->geo_curv==1)
        {
        x = p->XC2D[(ii-p->imin)*p->jmax + (jj-p->jmin)];
        y = p->YC2D[(ii-p->imin)*p->jmax + (jj-p->jmin)];
        }

        else
        {
        x = p->XN[ii+p->marge] + (a+0.5)/M*p->DXN[ii+p->marge];
        y = p->YN[jj+p->marge] + (c+0.5)/My*p->DYN[jj+p->marge];
        }

        p->XYout(x,y);
        const patch *q = at(x,y,m);

        if(q!=nullptr)
        {
        const double k = 0.5*q->cd*m*q->D;
        wK += k;
        wh += k*q->h;
        wp += q->waves ? k : 0.0;
        }
    }

    K = wK/(M*My);
    hv = wK>0.0 ? wh/wK : 0.0;
    plain = wp>0.5*wK;

    return wK>0.0;
}
