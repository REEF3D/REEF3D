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

#include"nhflow_lock.h"
#include"lexer.h"
#include"ghostcell.h"
#include<cmath>
#include<fstream>
#include<map>
#include<sstream>

// lock.txt: one element per line, # starts a comment, lengths in m, times in s, levels z in the coordinates of the grid.
//
// water of the filling system
//   reservoir <name> level z area A                 saving basin; area 0: constant level (canal reach)
//   junction <name>                                 where conduits meet
//   manifold <name> x0 x1 pieces n area A           pressure chamber or longitudinal culvert along x: n junctions <name>.1 ... n
//                                                   with conduits between them; <name>@x is the junction next to x
//   culvert <name> from a to b area A length L loss k [valve v]
//                                                   k: all losses (inlet, bends, friction, outlet 1) with the velocity Q/A
//   discharge at a schedule t Q t Q ...             prescribed discharge [m3/s] into junction a (instead of a reservoir)
//   ports <name> at a nozzles x0 dx nx y0 dy ny diameter D zeta k length l [direction ex ey ez] [z z0 z1]
//                                                   nx rows of ny round nozzles; at a manifold every nozzle hangs on the junction next
//                                                   to it. zeta: loss with the velocity in the nozzle, outlet included
//   ports <name> at a opening x0 x1 y0 y1 z0 z1 area A zeta k length l [direction ex ey ez] [valve v]
//                                                   side ports, openings in a gate, intakes. Without z (or z1 <= z0): in the bed.
//                                                   direction: of the jet into the grid (default 0 0 1)
//                                                   valve: a lift valve in the opening itself, it opens from below; the ports then
//                                                   may hang on a reservoir (filling through the openings of a gate)
// operation
//   valve <name> schedule t s t s ...               opening s = 0 ... 1, linear between the times
//   valve <name> gauges x1 y1 x2 y2 difference dh rate r start t0
//                                                   opens with the rate r [1/s], slower as the difference of the water level between
//                                                   the two gauges comes near dh, closes above it
//   sequence <name> start t0 residual dz close tc pause tp valves v1 T1 v2 T2 ...
//                                                   saving basins: v1 opens within T1 s, closes within tc s once the level of its
//                                                   reservoir is within dz of the chamber; tp s later the next one. A valve with
//                                                   gauges keeps the limit dh, 1/T is its rate
//   gate <name> x0 x1 y0 y1 crest t z t z ...       the bed of these columns follows the crest z(t), at least the bed of the grid
//                                                   (with a constant crest above the water: a lock wall). Use A 541, e.g. 0.3
// output (REEF3D_NHFLOW_Lock)
//   output dt
//   gauge x y                                       water level at a point
// ship in a closed chamber
//   closed tau                                      keep the volume of the water (nhflow_lock.h, 5.), tau about 10 s

bool nhflow_lock::active(lexer *p, ghostcell *pgc)
{
    int on=0;
    
    if(p->mpirank==0)
    {
    ifstream f("lock.txt");
    on = f.good() ? 1 : 0;
    }
    
    return pgc->globalisum(on)>0;
}

int nhflow_lock::find_node(const string &s, double) const
{
    const size_t at = s.find('@');
    
    if(at!=string::npos)
    {
        const string base = s.substr(0,at)+".";
        const double x = atof(s.substr(at+1).c_str());
        int best=-1;
        for(size_t q=0; q<N.size(); ++q)
        if(N[q].name.compare(0,base.size(),base)==0 && (best<0 || fabs(N[q].x-x)<fabs(N[best].x-x)))
        best=int(q);
        if(best<0)
        error("lock.txt: no manifold "+s);
        return best;
    }
    
    for(size_t q=0; q<N.size(); ++q)
    if(N[q].name==s)
    return int(q);
    
    error("lock.txt: no reservoir, junction or manifold "+s+" (define it above its use)");
}

int nhflow_lock::find_valve(const string &s) const
{
    for(size_t q=0; q<V.size(); ++q)
    if(V[q].name==s)
    return int(q);
    
    error("lock.txt: no valve "+s+" (define it above its use)");
}

// the openings of a group: one port (conduit + share of the openings) per junction
void nhflow_lock::add_ports(const string &name, const string &at, const vector<opening> &all, double area, double zeta, double length,
                            double ex, double ey, double ez, double z0, double z1, int v)
{
    map<int,vector<opening>> by;
    bool mani=true;
    
    for(const auto &n : N)
    if(n.name==at)
    mani=false;
    
    for(const auto &o : all)
    {
    ostringstream s;
    s<<at;
    if(mani) s<<"@"<<o.x;
    by[find_node(s.str(),o.x)].push_back(o);
    }
    
    const double e = sqrt(ex*ex + ey*ey + ez*ez);
    if(e<=0.0)
    error("lock.txt: ports "+name+": direction 0 0 0");
    
    for(auto &b : by)
    {
        port t;
        t.name=name;
        t.node=b.first;
        t.nx=ex/e; t.ny=ey/e; t.nz=ez/e;
        t.z0=z0; t.z1=z1;
        t.v=v;
        double w=0.0,x=0.0;
        for(const auto &o : b.second) { w += o.w; x += o.w*o.x; }
        t.A = area*w;
        t.x = x/w;
        t.o = b.second;
        for(auto &o : t.o) o.w /= w;
        
        link l;
        l.name=name;
        l.a=b.first;
        l.port=int(T.size());
        l.A=t.A;
        l.L=length;
        l.k=zeta;
        l.v=v;
        t.link=int(C.size());
        C.push_back(l);
        T.push_back(t);
    }
}

void nhflow_lock::read(lexer *p, ghostcell *pgc)
{
    ifstream f("lock.txt");
    if(!f.good())
    error("cannot read lock.txt on every rank");
    
    string line;
    
    while(getline(f,line))
    {
        const size_t h = line.find('#');
        if(h!=string::npos)
        line.erase(h);
        
        istringstream in(line);
        string key,name,w;
        if(!(in>>key))
        continue;
        
        auto bad = [&]() {error("lock.txt: cannot read the line: "+line);};
        auto num = [&]() {double x=0.0; if(!(in>>x)) bad(); return x;};
        auto word = [&](const string &s) {string x; if(!(in>>x) || x!=s) error("lock.txt: '"+s+"' expected in: "+line);};
        auto str = [&]() {string x; if(!(in>>x)) bad(); return x;};
        
        if(key=="output")
        dtout = num();
        
        else
        if(key=="closed")
        tauv = num();
        
        else
        if(key=="gauge")
        {
        gauge g;
        g.x=num(); g.y=num();
        M.push_back(g);
        }
        
        else
        if(key=="reservoir")
        {
        node n;
        n.name=str(); n.reservoir=true;
        word("level"); n.z=num();
        word("area");  n.area=num();
        n.fixed = n.area<=0.0;
        n.z0=n.z;
        N.push_back(n);
        }
        
        else
        if(key=="junction")
        {
        node n;
        n.name=str();
        N.push_back(n);
        }
        
        else
        if(key=="manifold")
        {
        name=str();
        const double x0=num(), x1=num();
        word("pieces"); const int m=int(num());
        word("area");   const double A=num();
        if(m<1 || A<=0.0 || x1<=x0) bad();
        const double dx=(x1-x0)/double(m);
            for(int q=0; q<m; ++q)
            {
            node n;
            n.name=name+"."+to_string(q+1);
            n.x=x0+(double(q)+0.5)*dx;
            N.push_back(n);
                if(q>0)
                {
                link l;
                l.name=name;
                l.a=int(N.size())-2; l.b=int(N.size())-1;
                l.A=A; l.L=dx; l.k=0.02*dx/sqrt(A);     // wall friction, Darcy 0.02
                C.push_back(l);
                }
            }
        }
        
        else
        if(key=="culvert")
        {
        link l;
        l.culvert=true;
        l.name=str();
        word("from"); l.a=find_node(str(),0.0);
        word("to");   l.b=find_node(str(),0.0);
        word("area"); l.A=num();
        word("length"); l.L=num();
        word("loss"); l.k=num();
            if(in>>w)
            {
            if(w!="valve") bad();
            l.v=find_valve(str());
            }
        if(l.A<=0.0) bad();
        C.push_back(l);
        }
        
        else
        if(key=="discharge")
        {
        inflow q;
        word("at"); q.node=find_node(str(),0.0);
        if(N[q.node].reservoir) error("lock.txt: discharge into the reservoir "+N[q.node].name);
        word("schedule");
        double a;
            while(in>>a)
            {
            q.t.push_back(a);
            q.q.push_back(num());
            }
        if(q.t.empty()) bad();
        P.push_back(q);
        }
        
        else
        if(key=="ports")
        {
        name=str();
        word("at");
        const string at=str();
        const string type=str();
        vector<opening> o;
        double A=0.0,z0=0.0,z1=0.0;
        
            if(type=="nozzles")
            {
            const double x0=num(), dx=num(); const int nx=int(num());
            const double y0=num(), dy=num(); const int ny=int(num());
            word("diameter");
            const double D=num();
            if(nx<1 || ny<1 || D<=0.0) bad();
            A=double(nx*ny)*0.25*3.14159265358979323846*D*D;
                for(int q=0; q<nx; ++q)
                for(int r=0; r<ny; ++r)
                o.push_back({x0+double(q)*dx, y0+double(r)*dy, 1.0/double(nx*ny)});
            }
            
            else
            if(type=="opening")
            {
            const double x0=num(), x1=num(), y0=num(), y1=num();
            z0=num(); z1=num();
            word("area"); A=num();
            if(A<=0.0 || x1<x0 || y1<y0) bad();
            const int nx = x1>x0 ? 64 : 1, ny = y1>y0 ? 64 : 1;
                for(int q=0; q<nx; ++q)
                for(int r=0; r<ny; ++r)
                o.push_back({x0+(double(q)+0.5)*(x1-x0)/double(nx), y0+(double(r)+0.5)*(y1-y0)/double(ny), 1.0/double(nx*ny)});
            }
            
            else
            bad();
        
        word("zeta");   const double k=num();
        word("length"); const double L=num();
        double ex=0.0,ey=0.0,ez=1.0;
        int v=-1;
            while(in>>w)
            {
            if(w=="direction") { ex=num(); ey=num(); ez=num(); }
            else if(w=="z")    { z0=num(); z1=num(); }
            else if(w=="valve") v=find_valve(str());
            else bad();
            }
        add_ports(name,at,o,A,k,L,ex,ey,ez,z0,z1,v);
        have_ports=true;
        }
        
        else
        if(key=="valve")
        {
        valve v;
        v.name=str();
        w=str();
            if(w=="schedule")
            {
            double a,b;
                while(in>>a)
                {
                b=num();
                if(!v.t.empty() && a<v.t.back()) error("lock.txt: the times of valve "+v.name+" go back");
                v.t.push_back(a);
                v.s.push_back(MIN(MAX(b,0.0),1.0));
                }
            if(v.t.empty()) bad();
            }
            
            else
            if(w=="gauges")
            {
            v.limited=true;
            v.x1=num(); v.y1=num(); v.x2=num(); v.y2=num();
            word("difference"); v.dhmax=num();
            word("rate");       v.rate=num();
            word("start");      v.tstart=num();
            if(v.dhmax<=0.0) bad();
            }
            
            else
            bad();
        V.push_back(v);
        }
        
        else
        if(key=="sequence")
        {
        sequence s;
        s.name=str();
        word("start");    s.t0=num();
        word("residual"); s.residual=num();
        word("close");    s.tclose=num();
        word("pause");    s.pause=num();
        word("valves");
            while(in>>w)
            {
            s.v.push_back(find_valve(w));
            s.topen.push_back(num());
            V[s.v.back()].seq=int(S.size());
            V[s.v.back()].open=0.0;
            }
        if(s.v.empty()) bad();
        S.push_back(s);
        }
        
        else
        if(key=="gate")
        {
        gate g;
        g.name=str();
        g.x0=num(); g.x1=num(); g.y0=num(); g.y1=num();
        word("crest");
        double a;
            while(in>>a)
            {
            g.t.push_back(a);
            g.z.push_back(num());
            }
        if(g.t.empty()) bad();
        G.push_back(g);
        have_gates=true;
        }
        
        else
        error("lock.txt: unknown keyword "+key);
    }
    
    if(have_gates && p->A541<=0.0 && p->mpirank==0)
    cout<<"!!! NHFLOW lock: gates without A 541: the closed gate next to deep water absorbs waves (A 541 0.5 makes it a wall)"<<endl;
}
