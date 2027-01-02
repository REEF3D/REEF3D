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


#include"sflow_structures.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include"sflow_subgrid.h"
#include<algorithm>
#include<iomanip>
#include<iostream>
#include<sstream>
#include<sys/stat.h>

using namespace std;

bool sflow_structures::on(const lexer *p)
{
    return p->A10==2 && p->A238==1;
}

sflow_structures::sflow_structures(lexer *p, fdm2D *b, ghostcell *pgc) : src(p), sides(p)
{
    if(p->A226!=1)
    stop(p,pgc,"the semi-implicit step (A 210 11/12/13) is needed");

    if(p->A220!=0)
    stop(p,pgc,"hydrostatic only (A 220 0)");

    if(p->G1>0 || p->geo_mb>0 || p->geo_curv==1)
    stop(p,pgc,"not with mesh refinement, multi-block and curvilinear grids");

    if(p->S10>0 || p->j_dir==0)
    stop(p,pgc,"not with sediment (S 10) and one cell in y");

    wd = p->wd;
    read(p,b,pgc);

    for(size_t n=0; n<st.size(); ++n)
    {
        structure &s = st[n];
        gauge_r.push_back(0);
        gauge_i.push_back(0);
        gauge_j.push_back(0);

        if(s.type==CULVERT || s.type==PUMP)
        {
            cell(p,pgc,s.x1,s.y1,s.r1,s.i1,s.j1,s.A1,s.name);
            cell(p,pgc,s.x2,s.y2,s.r2,s.i2,s.j2,s.A2,s.name);

            // the bed at the two ends
            auto bed = [&](int r, int a, int c) {return pgc->globalmax(r==1 ? (b->sg!=nullptr ? b->sg->low(a,c)+wd : b->bed(a,c)) : -1.0e20);};
            s.low1 = bed(s.r1,s.i1,s.j1);
            s.low2 = bed(s.r2,s.i2,s.j2);
            continue;
        }

        trace(p,b,pgc,int(n));

        double A;
        if(s.control)
        cell(p,pgc,s.cx,s.cy,gauge_r[n],gauge_i[n],gauge_j[n],A,s.name);
    }

    SLICELOOP4
    {
    src(i,j) = 0.0;
    sides(i,j) = 0.0;
    }

    if(p->mpirank==0)
    {
        mkdir("./REEF3D_SFLOW_Log",0777);

        for(structure &s : st)
        {
            out.emplace_back();

            if(reefckpt_open(out.back(),("./REEF3D_SFLOW_Log/REEF3D-SFLOW-Structure-"+s.name+".dat").c_str(),p->I45))
            {
            out.back()<<"# "<<s.name<<": time [s], discharge [m3/s], level on side 1 and side 2 [m]";
            out.back()<<(s.type==GATE ? ", opening [m]" : (s.breach ? ", breach width and bottom [m]" : ""));
            out.back()<<endl;
            }

            out.back()<<setprecision(10);
        }
    }
}

void sflow_structures::stop(lexer *p, ghostcell *pgc, const string &s) const
{
    if(p->mpirank==0)
    cout<<endl<<"!!! SFLOW structures (A 238 1): "<<s<<" !!!"<<endl<<endl;

    pgc->final(true);
    exit(1);
}

double sflow_structures::series::at(double x) const
{
    if(x<=t.front())
    return v.front();

    for(size_t k=1; k<t.size(); ++k)
    if(x<=t[k])
    return v[k-1] + (v[k]-v[k-1])*(x-t[k-1])/max(t[k]-t[k-1],1.0e-20);

    return v.back();
}

void sflow_structures::read(lexer *p, fdm2D *b, ghostcell *pgc)
{
    ifstream in("structures.dat");

    if(!in)
    stop(p,pgc,"no file structures.dat");

    string ln, key;
    structure *s = nullptr;
    int nl = 0;

    auto bad = [&](const string &m) {stop(p,pgc,"structures.dat line "+to_string(nl)+": "+m);};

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
            const vector<string> names = {"weir","gate","bridge","culvert","pump"};
            const size_t k = find(names.begin(),names.end(),key)-names.begin();

            if(k==names.size() || w.empty())
            bad("a structure starts with weir, gate, bridge, culvert or pump and its name");

            for(const structure &o : st)
            if(o.name==w[0])
            bad("the name "+w[0]+" is there twice");

            if(w[0].find_first_of("/\\")!=string::npos)
            bad("no slash in a name");

            st.emplace_back();
            s = &st.back();
            s->type = kind(k);
            s->name = w[0];
            s->pipe.L = -1.0;
            continue;
        }

        const kind t = s->type;
        const bool line = t==WEIR || t==GATE || t==BRIDGE;

        if(key=="end")
        {
            if(line && s->x.size()<2)
            bad(s->name+" has no line");

            if(t==WEIR && s->crest.size()!=1 && s->crest.size()!=s->x.size())
            bad(s->name+": one crest level, or one per point of the line");

            if(t==WEIR && s->breach && (s->zbot<-1.0e19 || s->B<=0.0 || (s->tstart<0.0 && s->zstart>1.0e19)))
            bad(s->name+": a breach needs bottom, start or level, and prescribed or erosion");

            if(t==GATE && s->open.t.empty())
            bad(s->name+" has no opening");

            if(t==PUMP && s->open.t.empty())
            bad(s->name+" has no capacity");

            if(t==BRIDGE && s->low>1.0e19)
            bad(s->name+" has no deck");

            if((t==CULVERT || t==PUMP) && s->x1==s->x2 && s->y1==s->y2)
            bad(s->name+": from and to are the same point");

            if(s->pipe.L<0.0)
            s->pipe.L = sqrt(pow(s->x2-s->x1,2.0) + pow(s->y2-s->y1,2.0));

            s = nullptr;
            continue;
        }

        if(key=="line" && line)
        {
            if(w.size()<4 || w.size()%2!=0)
            bad("line x1 y1 x2 y2 ...");

            for(size_t k=0; k<w.size(); k+=2)
            {
            double x = num(k), y = num(k+1);
            p->XYin(x,y);
            s->s.push_back(s->x.empty() ? 0.0 : s->s.back() + sqrt(pow(x-s->x.back(),2.0) + pow(y-s->y.back(),2.0)));
            s->x.push_back(x);
            s->y.push_back(y);
            }
        }
        else if(key=="crest" && t==WEIR) for(size_t k=0; k<max(w.size(),size_t(1)); ++k) s->crest.push_back(num(k));
        else if(key=="coef" && (t==WEIR || t==GATE || t==BRIDGE)) s->coef = num(0);
        else if(key=="breach" && t==WEIR) {s->breach = true; s->bx = num(0); s->by = num(1); p->XYin(s->bx,s->by);}
        else if(key=="start" && t==WEIR) s->tstart = num(0);
        else if(key=="level" && t==WEIR) s->zstart = num(0);
        else if(key=="bottom" && t==WEIR) s->zbot = num(0);
        else if(key=="prescribed" && t==WEIR) {s->B = num(0); s->T = max(num(1),1.0e-6);}
        else if(key=="erosion" && t==WEIR) {s->erosion = true; s->B = num(0); s->T = max(num(1),1.0e-6); s->uc = max(num(2),1.0e-3);}
        else if(key=="sill" && t==GATE) s->sill = num(0);
        else if((key=="opening" && t==GATE) || (key=="capacity" && t==PUMP))
        {
            if(w.empty())
            bad(key+" needs a value or a file");

            if(w[0].find_first_not_of("0123456789.+-eE")==string::npos)
            {
            s->open.t.assign(1,0.0);
            s->open.v.assign(1,num(0));
            }

            else
            {
                ifstream f(w[0]);
                double a, v;

                while(f>>a>>v)
                {
                s->open.t.push_back(a);
                s->open.v.push_back(v);
                }

                if(s->open.t.empty())
                bad("no values 't a' in the file "+w[0]);
            }
        }
        else if(key=="width" && t==GATE) s->clear = num(0);
        else if(key=="top" && t==GATE) s->ztop = num(0);
        else if(key=="contraction" && t==GATE) s->cc = num(0);
        else if(key=="control" && t==GATE)
        {
            s->control = true;
            s->cx = num(0); s->cy = num(1);
            p->XYin(s->cx,s->cy);
            s->zl = num(2); s->zh = num(3); s->rate = num(4); s->amin = num(5); s->amax = num(6);
        }
        else if(key=="deck" && t==BRIDGE) {s->low = num(0); s->deck = num(1);}
        else if(key=="piers" && t==BRIDGE)
        {
            s->pier = num(0);
            if(s->pier<0.0 || s->pier>=1.0)
            bad("piers: a share of the width, 0 to 1");
        }
        else if(key=="loss" && t==BRIDGE) s->K = num(0);
        else if(key=="from" && !line) {s->x1 = num(0); s->y1 = num(1); p->XYin(s->x1,s->y1); if(t==CULVERT) s->pipe.z1 = num(2);}
        else if(key=="to" && !line) {s->x2 = num(0); s->y2 = num(1); p->XYin(s->x2,s->y2); if(t==CULVERT) s->pipe.z2 = num(2);}
        else if(key=="circular" && t==CULVERT) {s->pipe.box = false; s->pipe.D = num(0);}
        else if(key=="box" && t==CULVERT) {s->pipe.box = true; s->pipe.B = num(0); s->pipe.D = num(1);}
        else if(key=="barrels" && t==CULVERT) s->pipe.number = num(0);
        else if(key=="length" && t==CULVERT) s->pipe.L = num(0);
        else if(key=="manning" && t==CULVERT) s->pipe.n = num(0);
        else if(key=="entrance" && t==CULVERT) s->pipe.ke = num(0);
        else if(key=="flap" && t==CULVERT) s->pipe.flap = true;
        else if(key=="start" && t==PUMP) s->zon = num(0);
        else if(key=="stop" && t==PUMP) s->zoff = num(0);
        else bad("unknown keyword '"+key+"' for "+s->name);
    }

    if(s!=nullptr)
    bad(s->name+" has no end");

    if(st.empty())
    stop(p,pgc,"structures.dat has no structure");

    for(structure &q : st)
    if(q.type==GATE)
    q.a = q.open.at(0.0);

    (void)b;
}

// the cell of a point: the rank that holds it, its indices there, its area
void sflow_structures::cell(lexer *p, ghostcell *pgc, double x, double y, int &r, int &ci, int &cj, double &A, const string &name) const
{
    r = 0;
    A = 0.0;

    for(int a=0; a<p->knox; ++a)
    if(x>=p->XN[a+marge] && x<p->XN[a+1+marge])
    for(int c=0; c<p->knoy; ++c)
    if(y>=p->YN[c+marge] && y<p->YN[c+1+marge])
    if(p->flagslice4[(a-p->imin)*p->jmax + c-p->jmin]>0)
    {
    r = 1;
    ci = a;
    cj = c;
    A = p->DXN[a+marge]*p->DYN[c+marge];
    }

    A = pgc->globalsum(A);

    if(pgc->globalisum(r)!=1)
    stop(p,pgc,name+": a point lies outside the water cells of the grid");
}

// the faces of a line: the centres of the two cells lie on different sides of one of its segments
void sflow_structures::trace(lexer *p, fdm2D *b, ghostcell *pgc, int n)
{
    structure &s = st[n];
    double total = 0.0;
    int count = 0;

    auto id = [&](int a, int c) {return (a-p->imin)*p->jmax + c-p->jmin;};

    for(int dir=1; dir<=2; ++dir)
    for(int a=(dir==1 ? -1 : 0); a<p->knox; ++a)
    for(int c=(dir==2 ? -1 : 0); c<p->knoy; ++c)
    {
        const int a2 = dir==1 ? a+1 : a, c2 = dir==2 ? c+1 : c;

        if(p->flagslice4[id(a,c)]<=0 || p->flagslice4[id(a2,c2)]<=0)
        continue;

        const double xa = p->XP[a+marge], ya = p->YP[c+marge], xb = p->XP[a2+marge], yb = p->YP[c2+marge];

        for(size_t k=0; k+1<s.x.size(); ++k)
        {
            const double tx = s.x[k+1]-s.x[k], ty = s.y[k+1]-s.y[k];
            const double L = sqrt(tx*tx + ty*ty);

            if(L<=0.0)
            continue;

            // a centre on the line counts to one side
            const double da = (xa-s.x[k])*ty - (ya-s.y[k])*tx, db = (xb-s.x[k])*ty - (yb-s.y[k])*tx;

            if((da>=0.0)==(db>=0.0))
            continue;

            const double r = da/(da-db);
            const double u = ((xa + r*(xb-xa) - s.x[k])*tx + (ya + r*(yb-ya) - s.y[k])*ty)/(L*L);

            if(u<-1.0e-9 || u>1.0+1.0e-9)
            continue;

            face f;
            f.n = n;
            f.dir = dir;
            f.i = a;
            f.j = c;
            f.s = s.s[k] + min(max(u,0.0),1.0)*L;
            f.len = dir==1 ? p->DYN[c+marge] : p->DXN[a+marge];
            f.w = (dir==1 ? fabs(ty) : fabs(tx))/L;
            f.own = dir==1 ? a>=0 : c>=0;
            f.open = false;
            f.sg = da>=0.0 ? 1.0 : -1.0;
            f.bed = b->sg!=nullptr ? b->sg->face_low(p,dir,a,c) : max(b->bed(a,c),b->bed(a2,c2));
            f.q = f.G1 = f.G2 = f.e1 = f.e2 = f.qn = 0.0;

            // the first face of two structures stays with the first one
            bool twice = false;
            for(const face &o : fc)
            if(o.dir==dir && o.i==a && o.j==c)
            twice = true;

            if(!twice)
            {
            fc.push_back(f);

                if(f.own)
                {
                total += f.w*f.len;
                ++count;
                }
            }

            break;
        }
    }

    total = pgc->globalsum(total);
    count = pgc->globalisum(count);

    if(count==0)
    stop(p,pgc,s.name+": the line crosses no face between two water cells");

    if(s.type==GATE && s.clear>0.0)
    for(face &f : fc)
    if(f.n==n)
    f.w *= s.clear/total;

    if(s.breach)
    {
        // the point of the line next to (bx,by)
        double best = 1.0e30;

        for(size_t k=0; k+1<s.x.size(); ++k)
        {
            const double tx = s.x[k+1]-s.x[k], ty = s.y[k+1]-s.y[k], L2 = max(tx*tx + ty*ty,1.0e-20);
            const double u = min(max(((s.bx-s.x[k])*tx + (s.by-s.y[k])*ty)/L2,0.0),1.0);
            const double d = pow(s.x[k]+u*tx-s.bx,2.0) + pow(s.y[k]+u*ty-s.by,2.0);

            if(d<best)
            {
            best = d;
            s.bs = s.s[k] + u*sqrt(L2);
            }
        }
    }

    if(p->mpirank==0)
    cout<<"SFLOW structure "<<s.name<<": "<<count<<" faces, "<<total<<" m across the line"<<endl;
}

double sflow_structures::level(lexer *p, ghostcell *pgc, slice &eta, int r, int ci, int cj) const
{
    const double z = r==1 ? eta(ci,cj) + p->wd : -1.0e20;
    return pgc->globalmax(z);
}

void sflow_structures::begin(lexer *p, fdm2D *b, ghostcell *pgc, double t)
{
    dt = p->dt;
    wd = p->wd;

    for(size_t n=0; n<st.size(); ++n)
    {
        structure &s = st[n];

        if(s.type==GATE)
        {
            if(s.control)
            {
                const double z = level(p,pgc,b->eta,gauge_r[n],gauge_i[n],gauge_j[n]);
                s.a += z>s.zh ? s.rate*dt : (z<s.zl ? -s.rate*dt : 0.0);
                s.a = min(max(s.a,s.amin),s.amax);
            }

            else
            s.a = max(s.open.at(t+dt),0.0);
        }

        if(s.type==PUMP)
        {
            s.cap = max(s.open.at(t+dt),0.0);
            const double z = level(p,pgc,b->eta,s.r1,s.i1,s.j1);

            if(z>=s.zon)
            s.running = true;

            if(z<=s.zoff)
            s.running = false;
        }

        if(s.breach)
        {
            // the levels at the breach (of the step before: log)
            if(!s.failed && ((s.tstart>=0.0 && t+dt>=s.tstart) || max(s.z1,s.z2)>s.zstart))
            {
                s.failed = true;
                s.t0 = s.tstart>=0.0 && t+dt>=s.tstart ? max(s.tstart,t) : t;

                // the crest at the breach
                s.top0 = s.crest[0];
                if(s.crest.size()>1)
                for(size_t k=0; k+1<s.x.size(); ++k)
                if(s.bs>=s.s[k])
                s.top0 = s.crest[k] + (s.crest[k+1]-s.crest[k])*min((s.bs-s.s[k])/max(s.s[k+1]-s.s[k],1.0e-20),1.0);

                if(p->mpirank==0)
                cout<<"SFLOW structure "<<s.name<<": breach from t = "<<s.t0<<" s"<<endl;
            }

            if(s.failed)
            {
                const double r = min((t+dt-s.t0)/s.T,1.0);
                s.bottom = s.top0 + (s.zbot-s.top0)*r;

                if(!s.erosion)
                s.width = s.B*r;

                else
                if(r<1.0 || s.width<s.B)
                s.width = s.B;

                // Verheij and van der Knaap (2003): dB/dt = f1 f2/ln(10) (g dh)^1.5/uc^2 / (1 + f2 g (t-t0)/uc),
                // f1 = 1.3, f2 = 0.04, dh the head over the breach
                else
                {
                    const double dh = max(max(s.z1,s.z2)-max(min(s.z1,s.z2),s.zbot),0.0);
                    s.width += dt*1.3*0.04/std::log(10.0)*pow(sflow_law::g*dh,1.5)/(s.uc*s.uc)
                             /(1.0 + 0.04*sflow_law::g*max(t-s.t0-s.T,0.0)/s.uc);
                }
            }
        }

        s.have0 = false;
        s.ha = s.hb = s.side = 0;
        s.Qs = s.Q;
    }

    // bridges: open below the low chord
    clear(p,sides);

    for(face &f : fc)
    {
        const int a2 = f.dir==1 ? f.i+1 : f.i, c2 = f.dir==2 ? f.j+1 : f.j;
        f.open = st[f.n].type==BRIDGE && max(b->eta(f.i,f.j),b->eta(a2,c2))+wd<=st[f.n].low;

        if(f.open)
        continue;

        if(f.i>=0 && f.j>=0)
        sides(f.i,f.j) = double(int(sides(f.i,f.j)) | (f.dir==1 ? 2 : 8));

        if(a2<p->knox && c2<p->knoy)
        sides(a2,c2) = double(int(sides(a2,c2)) | (f.dir==1 ? 1 : 4));
    }

    if(p->mpi_size>1 || p->periodic2==2)
    {
    pgc->gcslparax(p,sides,4);
    pgc->gcslparacox(p,sides,14);
    }
}

void sflow_structures::clear(lexer *p, slice &f) const
{
    // the cells next to the structures, no others are set
    for(const face &o : fc)
    {
        const int a2 = o.dir==1 ? o.i+1 : o.i, c2 = o.dir==2 ? o.j+1 : o.j;

        if(o.i>=0 && o.j>=0)
        f(o.i,o.j) = 0.0;

        if(a2<p->knox && c2<p->knoy)
        f(a2,c2) = 0.0;
    }

    each_cell([&](int a, int c) {f(a,c) = 0.0;});
}

void sflow_structures::close_faces(lexer*, slice &Hx, slice &Hy)
{
    for(const face &f : fc)
    if(!f.open)
    (f.dir==1 ? Hx : Hy)(f.i,f.j) = 0.0;
}

void sflow_structures::friction(lexer *p, fdm2D *b, slice &qx, slice &qy, slice &Hx, slice &Hy, slice &alx, slice &aly, slice &alc)
{
    // an open bridge: the pier loss dh = K u^2/2g over the distance of the two centres, gamma = K |u|/(2 dx), on the
    // face, and half of it on each of its two cells
    for(const face &f : fc)
    if(f.open)
    {
        const structure &s = st[f.n];
        const int a2 = f.dir==1 ? f.i+1 : f.i, c2 = f.dir==2 ? f.j+1 : f.j;
        const double H = f.dir==1 ? Hx(f.i,f.j) : Hy(f.i,f.j);

        if(H<=0.0)
        continue;

        const double u = fabs(f.dir==1 ? qx(f.i,f.j) : qy(f.i,f.j))/H;
        const double K = s.K>=0.0 ? s.K : sflow_law::piers(s.pier,min(u*u/(2.0*sflow_law::g*H),0.5));
        const double dx = f.dir==1 ? p->DXP[f.i+marge] : p->DYP[f.j+marge];
        const double gam = dt*K*u/(2.0*dx);
        slice &al = f.dir==1 ? alx : aly;

        al(f.i,f.j) = 1.0/(1.0/al(f.i,f.j) + gam);

        if(f.i>=0 && f.j>=0)
        alc(f.i,f.j) = 1.0/(1.0/alc(f.i,f.j) + 0.5*gam);

        if(a2<p->knox && c2<p->knoy)
        alc(a2,c2) = 1.0/(1.0/alc(a2,c2) + 0.5*gam);
    }
}

double sflow_structures::law(const face &f, double z1, double z2) const
{
    const structure &s = st[f.n];

    if(s.type==GATE)
    return sflow_law::gate(z1,z2,max(s.sill,f.bed),max(s.a-max(f.bed-s.sill,0.0),0.0),s.cc,s.coef,s.ztop);

    if(s.type==BRIDGE)
    return (1.0-s.pier)*sflow_law::deck(z1,z2,f.bed,s.low,max(s.deck,f.bed),s.K>=0.0 ? s.K : sflow_law::piers(s.pier,0.05),s.coef);

    // weir: the crest of the line, the open part of the face in the breach
    double zc = s.crest[0];

    if(s.crest.size()>1)
    for(size_t k=0; k+1<s.x.size(); ++k)
    if(f.s>=s.s[k])
    zc = s.crest[k] + (s.crest[k+1]-s.crest[k])*min((f.s-s.s[k])/max(s.s[k+1]-s.s[k],1.0e-20),1.0);

    double q = sflow_law::weir(z1,z2,max(zc,f.bed),s.coef);

    if(s.failed && s.width>0.0)
    {
        const double h = 0.5*f.w*f.len;
        const double r = h>0.0 ? min(max(min(f.s+h,s.bs+0.5*s.width) - max(f.s-h,s.bs-0.5*s.width),0.0)/(2.0*h),1.0) : 0.0;
        q = (1.0-r)*q + r*sflow_law::weir(z1,z2,max(min(s.bottom,zc),f.bed),s.coef);
    }

    return q;
}

void sflow_structures::derivatives(const face &f, double z1, double z2, double &q, double &G1, double &G2) const
{
    const double e = 1.0e-4;
    q = law(f,z1,z2);
    // no slope at a level on the bed of the face: with it the row of a dry cell there is coupled to nothing but its own film,
    // and the wetting and drying iteration turned it on and off at round-off until its limit of 20
    const double b = f.bed + 1.0e-9;
    G1 = z1>b ? max((law(f,z1+e,z2) - q)/e,0.0) : 0.0;
    G2 = z2>b ? max((q - law(f,z1,z2+e))/e,0.0) : 0.0;
}

double sflow_structures::point_law(const structure &s, double z1, double z2) const
{
    // over the last 5 cm above the bed (a pump: above its stop level) less: an inlet below the bed of its cell takes no more
    // water than the cell has
    auto fade = [](double h) {return min(max(h/0.05,0.0),1.0);};

    if(s.type==CULVERT)
    return s.pipe.Q(z1,z2)*(z1>=z2 ? fade(z1-s.low1) : fade(z2-s.low2));

    return s.running ? s.cap*fade(z1-max(s.zoff,s.low1)) : 0.0;
}

void sflow_structures::add(lexer *p, ghostcell *pgc, slice &eta, slice &ax, slice &ay, slice &bdiag, slice &rhs)
{
    // per cell and metre of the face: + dt/dx q into cell 2, - dt/dx q out of cell 1,
    // q = q* + G1 (e1 - e1*) - G2 (e2 - e2*) = c + Gs (e1 - e2) + (G1 - Gs) e1 - (G2 - Gs) e2, Gs = min(G1,G2).
    // The rest of the other cell (one of the last two terms) stays at the last iterate
    for(face &f : fc)
    if(!f.open)
    {
        const int a2 = f.dir==1 ? f.i+1 : f.i, c2 = f.dir==2 ? f.j+1 : f.j;
        const double q0 = f.q, z1 = f.e1, z2 = f.e2;
        f.e1 = eta(f.i,f.j);
        f.e2 = eta(a2,c2);
        derivatives(f,f.e1+wd,f.e2+wd,f.q,f.G1,f.G2);
        f.q *= f.w;
        f.G1 *= f.w;
        f.G2 *= f.w;

        // the iterates jump between two sides of the law: not less than the secant slope between them
        if(iterations<=0)
        f.S = 0.0;

        if(iterations>=4)
        {
        const double de = fabs(f.e1-z1) + fabs(f.e2-z2);
        f.S = max(f.S,de>1.0e-6 ? min(fabs(f.q-q0)/de,1.0e3) : 0.0);
        f.G1 = max(f.G1,f.S);
        f.G2 = max(f.G2,f.S);
        }

        const double Gs = min(f.G1,f.G2), g1 = f.G1-Gs, g2 = f.G2-Gs;
        const double c = f.q - Gs*(f.e1 - f.e2);
        const double d1 = f.dir==1 ? p->DXN[f.i+marge] : p->DYN[f.j+marge];
        const double d2 = f.dir==1 ? p->DXN[a2+marge] : p->DYN[c2+marge];

        (f.dir==1 ? ax : ay)(f.i,f.j) = dt*Gs;

        if(f.i>=0 && f.j>=0)
        {
        bdiag(f.i,f.j) += dt/d1*g1;
        rhs(f.i,f.j) -= dt/d1*(c - g1*f.e1);
        }

        if(a2<p->knox && c2<p->knoy)
        {
        bdiag(a2,c2) += dt/d2*g2;
        rhs(a2,c2) += dt/d2*(c + g2*f.e2);
        }
    }

    // culverts and pumps
    for(structure &s : st)
    if(s.type==CULVERT || s.type==PUMP)
    {
        if(s.r1==1)
        rhs(s.i1,s.j1) -= dt*s.Qs/s.A1;

        if(s.r2==1)
        rhs(s.i2,s.j2) += dt*s.Qs/s.A2;
    }

    (void)pgc;
}

bool sflow_structures::converged(lexer *p, ghostcell *pgc, slice &eta)
{
    double err = 0.0;

    for(face &f : fc)
    if(!f.open)
    {
        const int a2 = f.dir==1 ? f.i+1 : f.i, c2 = f.dir==2 ? f.j+1 : f.j;
        const double e1 = eta(f.i,f.j), e2 = eta(a2,c2);
        f.qn = f.q + f.G1*(e1-f.e1) - f.G2*(e2-f.e2);
        const double q = f.w*law(f,e1+wd,e2+wd);

        err = max(err,fabs(q-f.qn)/(1.0e-3 + 1.0e-3*fabs(q)));

        // the other cell at the last iterate (add)
        const double Gs = min(f.G1,f.G2);
        err = max(err,(fabs((f.G1-Gs)*(e1-f.e1)) + fabs((f.G2-Gs)*(e2-f.e2)))/(1.0e-3 + 1.0e-3*fabs(q)));
    }

    err = pgc->globalmax(err);

    for(structure &s : st)
    if(s.type==CULVERT || s.type==PUMP)
    {
        s.z1 = level(p,pgc,eta,s.r1,s.i1,s.j1);
        s.z2 = level(p,pgc,eta,s.r2,s.i2,s.j2);
        s.Q = s.Qs;

        const double q = point_law(s,s.z1,s.z2);
        const double r = q-s.Qs, tol = 1.0e-3 + 1.0e-3*fabs(q);
        const bool in = bracket(s,r);
        err = max(err,min(fabs(r),in && iterations>=4 ? s.qb-s.qa : 1.0e20)/tol);

        // the response of z1 - z2 to the discharge, at most that of two cells without neighbours
        const double full = dt*(1.0/s.A1 + 1.0/s.A2);
        const double dz = s.z1-s.z2;

        if(s.have0 && fabs(s.Qs-s.Q0)>1.0e-9*(1.0+fabs(s.Qs)) && fabs(s.Qs-s.Q0)*full>=noise)
        s.resp = min(max(-(dz-s.dz0)/((s.Qs-s.Q0)*full),1.0e-4),1.0);

        s.have0 = true;
        s.dz0 = dz;
        s.Q0 = s.Qs;

        const double e = 1.0e-4;
        const double h1 = s.A2/(s.A1+s.A2), h2 = s.A1/(s.A1+s.A2);   // how the change is shared by the two levels
        const double G = max((point_law(s,s.z1+e*h1,s.z2-e*h2) - q)/e,0.0);
        s.Qs += r/(1.0 + G*full*s.resp);

        // the secant inside the bracket, at least a hundredth of it away from its ends
        if(in && iterations>=4)
        {
        const double w = s.qb-s.qa;
        s.Qs = min(max(s.qa + w*s.ra/(s.ra-s.rb),s.qa+0.01*w),s.qb-0.01*w);
        }
    }

    return err<=1.0;
}

bool sflow_structures::bracket(structure &s, double r)
{
    // the iterate Qs with the residual r, > 0: more goes through. An end the other structures have moved past the new
    // iterate is given up; the end that stays a second time counts half (Illinois)
    if(r>0.0)
    {
        if(s.hb==1 && s.qb<=s.Qs)
        s.hb = 0;

        if(s.side==1)
        s.rb *= 0.5;

        s.qa = s.Qs;
        s.ra = r;
        s.ha = s.side = 1;
    }

    else
    {
        if(s.ha==1 && s.qa>=s.Qs)
        s.ha = 0;

        if(s.side==2)
        s.ra *= 0.5;

        s.qb = s.Qs;
        s.rb = r;
        s.hb = 1;
        s.side = 2;
    }

    return s.ha==1 && s.hb==1;
}

void sflow_structures::faces(lexer*, slice &qx, slice &qy) const
{
    for(const face &f : fc)
    if(!f.open)
    (f.dir==1 ? qx : qy)(f.i,f.j) = f.qn;
}

void sflow_structures::sources(lexer *p)
{
    clear(p,src);

    for(const face &f : fc)
    if(!f.open)
    {
        const int a2 = f.dir==1 ? f.i+1 : f.i, c2 = f.dir==2 ? f.j+1 : f.j;

        if(f.i>=0 && f.j>=0)
        src(f.i,f.j) -= f.qn/(f.dir==1 ? p->DXN[f.i+marge] : p->DYN[f.j+marge]);

        if(a2<p->knox && c2<p->knoy)
        src(a2,c2) += f.qn/(f.dir==1 ? p->DXN[a2+marge] : p->DYN[c2+marge]);
    }

    for(const structure &s : st)
    if(s.type==CULVERT || s.type==PUMP)
    {
        if(s.r1==1)
        src(s.i1,s.j1) -= s.Q/s.A1;

        if(s.r2==1)
        src(s.i2,s.j2) += s.Q/s.A2;
    }
}

void sflow_structures::log(lexer *p, ghostcell *pgc, slice &eta, slice &qx, slice &qy, double t)
{
    // lines: the discharge from side 1 (left of the line, looking along it) to side 2, the levels of the faces weighted with
    // their share of the line; at a breach those of the face next to its centre
    const size_t N = st.size();
    vector<double> Q(N,0.0), a(N,0.0), z1(N,0.0), z2(N,0.0), best(N,1.0e20);

    for(const face &f : fc)
    if(f.own && st[f.n].breach)
    best[f.n] = min(best[f.n],fabs(f.s-st[f.n].bs));

    for(size_t n=0; n<N; ++n)
    if(st[n].breach)
    best[n] = pgc->globalmin(best[n]);

    for(const face &f : fc)
    if(f.own)
    {
        const int a2 = f.dir==1 ? f.i+1 : f.i, c2 = f.dir==2 ? f.j+1 : f.j;
        const double q = f.open ? (f.dir==1 ? qx(f.i,f.j) : qy(f.i,f.j)) : f.qn;
        const double w = st[f.n].breach ? (fabs(f.s-st[f.n].bs)<=best[f.n]+1.0e-9 ? 1.0 : 0.0) : f.w*f.len;

        // side 1 lies to the left of the line, where da < 0
        const double e1 = eta(f.i,f.j)+wd, e2 = eta(a2,c2)+wd;
        Q[f.n] += (f.sg<0.0 ? 1.0 : -1.0)*q*f.len;
        a[f.n] += w;
        z1[f.n] += w*(f.sg<0.0 ? e1 : e2);
        z2[f.n] += w*(f.sg<0.0 ? e2 : e1);
    }

    for(size_t n=0; n<N; ++n)
    {
        structure &s = st[n];

        if(s.type!=CULVERT && s.type!=PUMP)
        {
        const double w = max(pgc->globalsum(a[n]),1.0e-20);
        s.Q = pgc->globalsum(Q[n]);
        s.z1 = pgc->globalsum(z1[n])/w;
        s.z2 = pgc->globalsum(z2[n])/w;
        }

        if(p->mpirank==0)
        {
            out[n]<<t<<" "<<s.Q<<" "<<s.z1<<" "<<s.z2;

            if(s.type==GATE)
            out[n]<<" "<<s.a;

            if(s.breach)
            out[n]<<" "<<s.width<<" "<<(s.failed ? s.bottom : s.crest[0]);

            out[n]<<"\n";
        }
    }
}

void sflow_structures::ckpt_state(vector<double> &v) const
{
    v.push_back(double(st.size()));

    for(const structure &s : st)
    for(double q : {double(s.type),double(s.failed),s.t0,s.width,s.bottom,s.top0,s.a,double(s.running),s.Q,s.z1,s.z2,s.resp})
    v.push_back(q);
}

bool sflow_structures::ckpt_restore(const vector<double> &v)
{
    if(v.size()!=1+12*st.size() || int(v[0])!=int(st.size()))
    return false;

    size_t k = 1;

    for(structure &s : st)
    {
        if(int(v[k])!=int(s.type))
        return false;

        s.failed = v[k+1]>0.5;
        s.t0 = v[k+2]; s.width = v[k+3]; s.bottom = v[k+4]; s.top0 = v[k+5]; s.a = v[k+6];
        s.running = v[k+7]>0.5;
        s.Q = v[k+8]; s.z1 = v[k+9]; s.z2 = v[k+10]; s.resp = v[k+11];
        k += 12;
    }

    return true;
}
