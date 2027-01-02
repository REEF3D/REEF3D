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

#include"sflow_transport.h"
#include"lexer.h"
#include"ghostcell.h"
#include"looping.h"
#include<algorithm>
#include<sstream>

using namespace std;

// transport.dat (sflow_transport.h)

void sflow_transport::read(lexer *p, ghostcell *pgc)
{
    ifstream in("transport.dat");
    string ln, key;
    int nl = 0, block = 0;      // block: 0 none, 1 a substance, 2 the bed
    substance *s = nullptr;

    auto bad = [&](const string &m) {stop(p,pgc,"transport.dat line "+to_string(nl)+": "+m);};

    if(!in)
    stop(p,pgc,"no file transport.dat");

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

        auto isnum = [&](size_t k)
        {
            size_t used = 0;
            try {(void)stod(w[k],&used);} catch(...) {used = 0;}
            return used==w[k].size();
        };

        auto num = [&](size_t k)
        {
            if(k>=w.size())
            bad("'"+key+"' needs more values");

            if(!isnum(k))
            bad("'"+w[k]+"' is not a number");

            return stod(w[k]);
        };

        auto opt = [&](size_t k, double d) {return k<w.size() ? num(k) : d;};

        auto val = [&](size_t k)
        {
            series q;

            if(k>=w.size())
            bad("'"+key+"' needs a value or a file");

            if(isnum(k))
            {
            q.set(num(k));
            return q;
            }

            ifstream f(w[k]);
            string r;

            while(getline(f,r))
            {
                istringstream e(r.substr(0,r.find('#')));
                double a, v;

                if(e>>a>>v)
                {
                    if(!q.t.empty() && a<=q.t.back())
                    bad("the times in "+w[k]+" do not increase");

                    q.t.push_back(a);
                    q.v.push_back(v);
                }
            }

            if(q.t.empty())
            bad("no values 't v' in the file "+w[k]);

            return q;
        };

        auto where = [&](size_t k)
        {
            box b;

            if(k<w.size())
            {
                if(w[k]!="in")
                bad("'"+w[k]+"': only 'in x1 x2 y1 y2' may follow here");

                b.all = false;
                b.x1 = min(num(k+1),num(k+2));
                b.x2 = max(num(k+1),num(k+2));
                b.y1 = min(num(k+3),num(k+4));
                b.y2 = max(num(k+3),num(k+4));
            }

            return b;
        };

        if(block==0)
        {
            if(key=="diffusion") {K0 = num(0); Kstar = opt(1,0.0);}
            else if(key=="water_temperature") Tfix = num(0);
            else if(key=="salinity")
            {
                if(w.empty())
                bad("salinity needs a value or the name of a substance");

                if(isnum(0)) Sfix = num(0); else Sname = w[0];
            }
            else if(key=="weather")
            {
                if(w.empty() || !wt.read(w[0]))
                bad("no lines 't air humidity cloud wind sun' with increasing t in the weather file");
            }
            else if(key=="bed") block = 2;
            else if(key=="substance" || key=="temperature" || key=="oxygen" || key=="bacteria" || key=="mud")
            {
                sb.emplace_back(new substance);
                s = sb.back().get();
                s->name = key=="temperature" || key=="oxygen" ? key : (w.empty() ? "" : w[0]);
                s->type = key=="temperature" ? HEAT : (key=="oxygen" ? OXYGEN : (key=="bacteria" ? BACTERIA : (key=="mud" ? MUD : PLAIN)));
                s->unit = key=="temperature" ? "C" : (key=="oxygen" ? "g/m3" : (key=="mud" ? "kg/m3" : (key=="bacteria" ? "1/m3" : "g/m3")));

                if(s->name.empty() || s->name.find_first_of("/\\\"<>&")!=string::npos)
                bad(key+" needs a name (no / \\ \" < > &)");

                for(const char *q : {"time","x","y","i","j","u","v","bed_level","water_level","water_depth","eddy_viscosity","rain"})
                if(s->name==q)
                bad("the name "+s->name+" is one of the variables of the output, choose another one");

                for(size_t n=0; n+1<sb.size(); ++n)
                if(sb[n]->name==s->name)
                bad("the name "+s->name+" is there twice");

                block = 1;
            }
            else bad("unknown keyword '"+key+"'");

            continue;
        }

        if(key=="end")
        {
            block = 0;
            continue;
        }

        if(block==2)
        {
            if(key=="layer")
            {
                layer q;
                q.m0 = num(0);
                q.taue = num(1);
                q.M = num(2);
                q.rho = num(3);
                q.r = opt(4,0.0);

                if(q.m0<0.0 || q.taue<=0.0 || q.M<0.0 || q.rho<=0.0 || q.r<0.0)
                bad("layer: mass, critical stress, erosion rate, dry density [, consolidation]");

                lay.push_back(q);
            }
            else if(key=="roughness") nbed = num(0);
            else if(key=="area")
            {
                box q;
                q.all = false;
                q.x1 = min(num(0),num(1));
                q.x2 = max(num(0),num(1));
                q.y1 = min(num(2),num(3));
                q.y2 = max(num(2),num(3));
                bedarea.push_back(q);
            }
            else if(key=="map")
            {
                if(w.empty())
                bad("map needs a file");

                bedmap = w[0];
            }
            else if(key=="waves")
            {
                wav = w.empty() ? 1 : 2;

                if(wav==2)
                {
                wH = val(0);
                wT = val(1);
                }
            }
            else bad("unknown keyword '"+key+"' for the bed");

            continue;
        }

        const kind t = s->type;

        if(key=="unit")
        {
            if(w.empty())
            bad("unit needs a text");
            s->unit = w[0];
        }
        else if(key=="initial")
        {
            start_value q;

            if(!w.empty() && w[0]=="raster")
            {
                if(w.size()<2)
                bad("initial raster needs a file");
                q.file = w[1];
            }

            else
            {
            q.c = num(0);
            q.b = where(1);
            }

            s->ini.push_back(q);
        }
        else if(key=="inflow") {inflow q; q.c = val(0); q.b = where(1); s->in.push_back(q);}
        else if(key=="rain") s->rain = val(0);
        else if(key=="runoff") s->runoff = val(0);
        else if(key=="source") {source q; q.ID = int(num(0)); q.c = val(1); s->src.push_back(q);}
        else if(key=="load")
        {
            load q;
            q.x = num(0);
            q.y = num(1);
            q.q = val(2);
            double x = q.x, y = q.y;
            p->XYin(x,y);
            int a = -1, c = -1;

            if(p->geo_curv==1)
            q.r = p->geo_cell(x,y,a,c) ? 1 : 0;

            else
            {
                for(int n=0; n<p->knox; ++n)
                if(x>=p->XN[n+marge] && x<p->XN[n+1+marge])
                a = n;

                for(int n=0; n<p->knoy; ++n)
                if(p->j_dir==0 || (y>=p->YN[n+marge] && y<p->YN[n+1+marge]))
                c = n;

                q.r = a>=0 && c>=0 ? 1 : 0;
            }

            if(q.r==1 && p->flagslice4[(a-p->imin)*p->jmax + (c-p->jmin)]<0)
            q.r = 0;

            q.i = a;
            q.j = c;

            if(pgc->globalisum(q.r)!=1)
            bad("the load lies in no fluid cell of the grid");

            s->ld.push_back(q);
        }
        else if(key=="decay") {s->k = num(0); s->theta = opt(1,1.047);}
        else if(key=="settling" && t!=MUD) s->w = num(0);
        else if(key=="product")
        {
            if(w.empty())
            bad("product NAME y");

            product q;
            q.name = w[0];
            q.y = opt(1,1.0);
            s->pr.push_back(q);
        }
        else if(key=="excess" && t==HEAT) {s->Kex = num(0); s->Tex = num(1);}
        else if(key=="oxidation" && t==OXYGEN)
        {
            if(w.empty())
            bad("oxidation NAME k [o] [theta]");

            oxidation q;
            q.name = w[0];
            q.k = num(1);
            q.o = opt(2,1.0);
            q.theta = opt(3,1.047);
            s->ox.push_back(q);
        }
        else if(key=="saturation_half" && t==OXYGEN) s->half = num(0);
        else if(key=="sediment" && t==OXYGEN) {s->sod = num(0); s->sodtheta = opt(1,1.065);}
        else if(key=="production" && t==OXYGEN) {s->P = num(0); s->R = num(1);}
        else if(key=="reaeration" && t==OXYGEN)
        {
            const vector<string> n = {"covar","oconnor","churchill","owens"};
            const size_t k = w.empty() ? 9 : size_t(find(n.begin(),n.end(),w[0])-n.begin());
            s->law = int(k);

            if(k>=n.size())
            {
            s->law = 4;
            s->ka = num(0);
            }
        }
        else if(key=="light" && t==BACTERIA) s->ke = num(0);
        else if(key=="settling" && t==MUD) s->md.ws = num(0);
        else if(key=="floc" && t==MUD) {s->md.k = num(0); s->md.m = num(1); s->md.cf = opt(2,5.0); s->md.cgel = opt(3,80.0);}
        else if(key=="turbulence" && t==MUD) {s->md.a = num(0); s->md.b = num(1);}
        else if(key=="deposition" && t==MUD) s->md.taud = num(0);
        else if(key=="teeter" && t==MUD) s->md.teeter = true;
        else bad("unknown keyword '"+key+"' for "+s->name);
    }

    if(block!=0)
    bad("the last block has no end");

    if(sb.empty())
    stop(p,pgc,"transport.dat has no substance");

    for(size_t n=0; n<sb.size(); ++n)
    {
        if(sb[n]->type==HEAT) nT = int(n);
        if(sb[n]->type==MUD) muds.push_back(int(n));
        if(sb[n]->name==Sname) nS = int(n);

        for(product &q : sb[n]->pr)
        {
            for(size_t k=0; k<sb.size(); ++k)
            if(sb[k]->name==q.name && k!=n)
            q.n = int(k);

            if(q.n<0)
            stop(p,pgc,"product: no substance "+q.name);
        }

        for(oxidation &q : sb[n]->ox)
        {
            for(size_t k=0; k<sb.size(); ++k)
            if(sb[k]->name==q.name && k!=n)
            q.n = int(k);

            if(q.n<0)
            stop(p,pgc,"oxidation: no substance "+q.name);
        }
    }

    if(!Sname.empty() && nS<0)
    stop(p,pgc,"salinity: no substance "+Sname);

    if(!lay.empty() && muds.empty())
    stop(p,pgc,"a bed without mud");

    if(wav==1 && p->A750==0)
    stop(p,pgc,"the bed takes 'waves' of REEF3D::SEASTATE (A 750); without it: waves H T");
}
