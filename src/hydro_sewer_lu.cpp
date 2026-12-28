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

#include"hydro_sewer_lu.h"
#include<algorithm>
#include<map>
#include<set>

void hydro_sewer_lu::pattern(int nn, const std::vector<std::pair<int,int>> &edges)
{
    n = nn;
    std::vector<std::map<int,int>> adj(n);      // neighbour -> entry

    lowkey.clear();
    slot.assign(edges.size(),-1);

    auto entry = [&](int i, int j)
    {
        auto it = adj[i].find(j);

        if(it!=adj[i].end())
        return it->second;

        const int s = (int)lowkey.size();
        lowkey.push_back(-1);
        adj[i][j] = s;
        adj[j][i] = s;
        return s;
    };

    for(size_t e=0;e<edges.size();++e)
    slot[e] = entry(edges[e].first,edges[e].second);

    std::set<std::pair<int,int>> queue;         // (degree, unknown)

    for(int i=0;i<n;++i)
    queue.insert({(int)adj[i].size(),i});

    order.clear();
    ptr.assign(1,0);
    tptr.assign(1,0);
    nbr.clear();
    ent.clear();
    tgt.clear();

    while(!queue.empty())
    {
        const int k = queue.begin()->second;
        queue.erase(queue.begin());
        order.push_back(k);

        std::vector<int> nb;

        for(auto &a : adj[k])
        {
            nb.push_back(a.first);
            nbr.push_back(a.first);
            ent.push_back(a.second);
            lowkey[a.second] = k;
        }
        ptr.push_back((int)nbr.size());

        for(int i : nb)
        queue.erase({(int)adj[i].size(),i});

        for(int i : nb)
        adj[i].erase(k);

        for(size_t a=0;a<nb.size();++a)
        for(size_t b=a+1;b<nb.size();++b)
        tgt.push_back(entry(nb[a],nb[b]));

        tptr.push_back((int)tgt.size());

        for(int i : nb)
        queue.insert({(int)adj[i].size(),i});
    }

    d.assign(n,0.0);
    up.assign(lowkey.size(),0.0);
    lo.assign(lowkey.size(),0.0);
}

void hydro_sewer_lu::clear()
{
    std::fill(d.begin(),d.end(),0.0);
    std::fill(up.begin(),up.end(),0.0);
    std::fill(lo.begin(),lo.end(),0.0);
}

void hydro_sewer_lu::restore()
{
    std::fill(d.begin(),d.end(),0.0);
    up = up0;
    lo = lo0;
}

void hydro_sewer_lu::solve(std::vector<double> &x)
{
    // elimination
    for(int q=0;q<n;++q)
    {
        const int k = order[q];
        const double inv = 1.0/d[k];
        int t = tptr[q];

        for(int a=ptr[q];a<ptr[q+1];++a)
        {
            const int i = nbr[a];
            const double l = lo[ent[a]]*inv;    // row i, column k

            x[i] -= l*x[k];
            d[i] -= l*up[ent[a]];

            for(int b=a+1;b<ptr[q+1];++b)
            {
                const int j = nbr[b], s = tgt[t++];
                const double m = lo[ent[b]]*inv;

                // (i,j) -= l U(k,j), (j,i) -= m U(k,i)
                (lowkey[s]==i ? up : lo)[s] -= l*up[ent[b]];
                (lowkey[s]==j ? up : lo)[s] -= m*up[ent[a]];
            }
        }
    }

    // back substitution
    for(int q=n-1;q>=0;--q)
    {
        const int k = order[q];
        double r = x[k];

        for(int a=ptr[q];a<ptr[q+1];++a)
        r -= up[ent[a]]*x[nbr[a]];

        x[k] = r/d[k];
    }
}
