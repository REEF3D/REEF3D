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

#include"hydro_sewer.h"
#include<algorithm>
#include<cmath>

/*--------------------------------------------------------------------
REEF3D::HYDRO sewer: what runs by the clock and by rules
  dry_flow()  dry weather flow with its patterns
  settings()  start and stop levels of the pumps, control rules, gates
As in SWMM: the levels first, then the rules; for a link that several rules
address the first rule counts, a later one only with a higher priority
--------------------------------------------------------------------*/

namespace
{
const double day = 86400.0;

// month 0..11 of a day since 1970-01-01, proleptic Gregorian calendar
int month_of(long d)
{
    d += 719468;
    const long era = (d>=0 ? d : d-146096)/146097;
    const long e = d - era*146097;
    const long y = (e - e/1460 + e/36524 - e/146096)/365;
    const long m = (5*(e - (365*y + y/4 - y/100)) + 2)/153;      // from March
    return (int)((m+2)%12);
}
}

double hydro_sewer::dry_flow(const node &nd, double tt) const
{
    const double s = clock0 + tt;
    const long d = day0 + (long)std::floor(s/day);
    const int hour = std::min(23,(int)((s - day*std::floor(s/day))/3600.0));
    const int wd = (int)(((d+4)%7+7)%7);                         // 1970-01-01 was a Thursday, Sunday 0
    const bool weekend = wd==0 || wd==6;
    double sum = 0.0;

    auto factor = [&](int p, int k)
    {
        return p>=0 && k<(int)patterns[p].f.size() ? patterns[p].f[k] : 1.0;
    };

    for(const dryflow &q : nd.dry)
    sum += q.q*factor(q.pat[0],month_of(d))*factor(q.pat[1],wd)*factor(weekend && q.pat[3]>=0 ? q.pat[3] : q.pat[2],hour);

    return sum;
}

bool hydro_sewer::holds(const condition &c, double dt) const
{
    double v = 0.0, eps = 0.0;

    switch(c.what)
    {
        case NODE_DEPTH: v = nodes[c.k].eta - nodes[c.k].z; break;
        case NODE_HEAD: v = nodes[c.k].eta; break;
        case NODE_VOLUME: v = node_volume(c.k); break;
        case LINK_FLOW: v = links[c.k].Q; break;
        case LINK_SETTING: v = links[c.k].setting; break;
        case TIME: v = t; eps = 0.5*dt; break;
        case CLOCK: v = std::fmod(clock0+t,day); eps = 0.5*dt; break;

        // false while the link is in the other state
        case TIME_OPEN:
        case TIME_CLOSED:
        if((links[c.k].setting>0.0)!=(c.what==TIME_OPEN))
        return false;

        v = t - links[c.k].tset;
        eps = 0.5*dt;
        break;
    }

    switch(c.rel)
    {
        case LT: return v<c.v;
        case LE: return v<=c.v;
        case GT: return v>c.v;
        case GE: return v>=c.v;
        case EQ: return eps>0.0 ? v>=c.v-eps && v<c.v+eps : v==c.v;
        case NE: return eps>0.0 ? v<c.v-eps || v>=c.v+eps : v!=c.v;
    }
    return false;
}

void hydro_sewer::settings(double dt)
{
    std::vector<int> pumps;

    for(size_t l=0;l<links.size();++l)
    if(links[l].type==PUMP && (links[l].on>0.0 || links[l].off>0.0))
    pumps.push_back((int)l);

    if(pumps.empty() && rules.empty())
    return;

    // the setting every link is to take
    std::vector<int> by(links.size(),-1);
    std::vector<double> to(links.size());

    for(size_t l=0;l<links.size();++l)
    to[l] = links[l].type==PUMP ? links[l].setting : links[l].target;

    for(int l : pumps)
    {
        const link &lk = links[l];
        const double h = nodes[lk.a].eta - nodes[lk.a].z;

        if(lk.off>0.0 && lk.setting>0.0 && h<lk.off)
        to[l] = 0.0;

        if(lk.on>0.0 && lk.setting==0.0 && h>lk.on)
        to[l] = 1.0;
    }

    for(size_t r=0;r<rules.size();++r)
    {
        bool ok = true;

        for(const condition &c : rules[r].when)
        {
            if(c.either)
            ok = ok || holds(c,dt);

            else
            {
                if(!ok)
                break;

                ok = holds(c,dt);
            }
        }

        for(const action &a : ok ? rules[r].then : rules[r].otherwise)
        if(by[a.l]<0 || rules[r].priority>rules[by[a.l]].priority)
        {
            by[a.l] = (int)r;
            to[a.l] = a.setting;
        }
    }

    for(size_t l=0;l<links.size();++l)
    {
        link &lk = links[l];
        lk.target = to[l];

        if(lk.target==lk.setting)
        continue;

        const bool was = lk.setting>0.0;

        if(lk.type==ORIFICE && lk.rate>dt)
        lk.setting += std::max(-dt/lk.rate,std::min(dt/lk.rate,to[l]-lk.setting));

        else
        lk.setting = to[l];

        // opened or closed: the times of the rules run from here (SWMM starts them again at every step while a gate moves)
        if(was!=(lk.setting>0.0))
        {
            lk.tset = t;
            ++switched;
        }
    }
}
