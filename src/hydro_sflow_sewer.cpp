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

#include"hydro_sflow_sewer.h"
#include"hydro_sflow_leaves.h"
#include"hydro_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"sflow_subgrid.h"
#include"slice.h"
#include"reefckpt.h"
#include<algorithm>
#include<cmath>
#include<iomanip>
#include<iostream>
#include<sstream>
#include<sys/stat.h>
#include<sys/types.h>

using namespace std;

hydro_sflow_sewer::~hydro_sflow_sewer()
{
    delete leaves;
}

void hydro_sflow_sewer::stop(lexer *p, ghostcell *pgc, const string &msg) const
{
    if(p->mpirank==0)
    cout<<endl<<"!!! HYDRO sewer: "<<msg<<" !!!"<<endl<<endl;

    pgc->final(true);
}

// the surface node of a point: the cell that holds it, with R > 0 also the cells whose centre lies within R;
// a cell belongs to one surface node, openings that share a cell share the node
int hydro_sflow_sewer::surface_node(lexer *p, ghostcell *pgc, double x, double y, double R)
{
    const double xw = x, yw = y;

    vector<array<int,3>> own;           // grid, cell
    int ci,cj;

    auto fluid = [](lexer *q, int a, int c) { return q->flagslice4[(a-q->imin)*q->jmax + (c-q->jmin)]>0; };

    for(size_t g=0;g<gr.size() && own.empty();++g)
    {
        lexer *q = gr[g].first;
        double xq = xw, yq = yw;
        q->XYin(xq,yq);

        if(gr.size()==1)
        {
            if(q->geo_cell(xq,yq,ci,cj) && fluid(q,ci,cj))
            own.push_back({(int)g,ci,cj});
        }

        else
        if(gr[g].second->hydro->locate(q,xq,yq,ci,cj))
        own.push_back({(int)g,ci,cj});
    }

    if(pgc->globalisum((int)own.size())==0)
    return -1;

    if(R>0.0)
    for(size_t g=0;g<gr.size();++g)
    {
        lexer *q = gr[g].first;
        double xq = xw, yq = yw;
        q->XYin(xq,yq);

        for(int a=0;a<q->knox;++a)
        for(int c=0;c<q->knoy;++c)
        {
            const double xc = q->geo_curv==1 ? q->XC2D[(a-q->imin)*q->jmax + (c-q->jmin)] : q->XP[a+q->marge];
            const double yc = q->geo_curv==1 ? q->YC2D[(a-q->imin)*q->jmax + (c-q->jmin)] : q->YP[c+q->marge];
            const array<int,3> o = {(int)g,a,c};

            if((xc-xq)*(xc-xq)+(yc-yq)*(yc-yq)<=R*R && fluid(q,a,c) && find(own.begin(),own.end(),o)==own.end())
            own.push_back(o);
        }
    }

    // the surface node that has one of the cells already
    int s = -1;

    for(const auto &o : own)
    for(const cell &c : cells)
    if(c.g==o[0] && c.i==o[1] && c.j==o[2])
    s = max(s,c.s);

    s = pgc->globalimax(s);

    if(s<0)
    {
        s = (int)surf.size();
        hydro_sewer::node nd;
        nd.id = "surface" + to_string(s);
        nd.type = hydro_sewer::SURFACE;
        nd.x = xw;
        nd.y = yw;
        surf.push_back((int)net.nodes.size());
        net.nodes.push_back(nd);
    }

    for(const auto &o : own)
    {
        bool there = false;

        for(const cell &c : cells)
        there = there || (c.g==o[0] && c.i==o[1] && c.j==o[2]);

        if(!there)
        cells.push_back({s,o[0],o[1],o[2],gr[o[0]].first->cellarea(o[1],o[2])});
    }
    return s;
}

void hydro_sflow_sewer::read_inlets(lexer *p, ghostcell *pgc)
{
    covers.assign(net.nodes.size(),cover());

    ifstream in("hydro_sewer_inlets.dat");
    const int there = in ? 1 : 0;

    if(pgc->globalimin(there)==0)
    {
        if(p->mpirank==0)
        cout<<"!!! HYDRO sewer: no hydro_sewer_inlets.dat, no gullies: the surface water gets into the pipes only through manholes"
            <<" that lost their cover"<<endl;
        return;
    }

    string line;
    int nl = 0;
    double plate = 0.0, keep = 0.7, least = 0.0;

    while(getline(in,line))
    {
        ++nl;
        const size_t c = line.find('#');

        if(c!=string::npos)
        line.erase(c);

        istringstream ls(line);
        string kind, id;

        if(!(ls>>kind))
        continue;

        const string where = "hydro_sewer_inlets.dat line " + to_string(nl) + ": ";

        if(kind=="inlet")
        {
            inlet q = {};

            if(!(ls>>q.x>>q.y>>id>>q.L>>q.A) || q.L<=0.0 || q.A<=0.0)
            stop(p,pgc,where + "inlet x y node L A [blocked], L and A > 0");

            if(!(ls>>q.blocked))
            q.blocked = 0.0;

            if(q.blocked<0.0 || q.blocked>1.0)
            stop(p,pgc,where + "the blocked fraction is between 0 and 1");

            q.plate = plate>0.0 ? plate : 2.0*q.A;
            q.keep = keep;
            q.least = least;

            if(q.plate<q.A)
            stop(p,pgc,where + "the grate is smaller than its open area");

            q.node = id=="*" ? -1 : net.find_node(id);

            if(id=="*")
            {
                double best = 1.0e300;

                for(size_t k=0;k<net.nodes.size();++k)
                if(net.nodes[k].type==hydro_sewer::JUNCTION && net.nodes[k].placed)
                {
                    const double d = pow(net.nodes[k].x-q.x,2.0) + pow(net.nodes[k].y-q.y,2.0);

                    if(d<best)
                    {
                        best = d;
                        q.node = (int)k;
                    }
                }
            }

            if(q.node<0 || net.nodes[q.node].type==hydro_sewer::OUTFALL)
            stop(p,pgc,where + "no manhole or basin '" + id + "' in the network");

            inlets.push_back(q);
        }

        else
        if(kind=="cover")
        {
            cover q;

            if(!(ls>>id>>q.D>>q.m) || q.D<=0.0 || q.m<0.0)
            stop(p,pgc,where + "cover node D m [cw cd], D > 0, m >= 0");

            double a,b;

            if(ls>>a>>b)
            {
                q.cw = a;
                q.cd = b;
            }

            const int k = net.find_node(id);

            if(k<0 || net.nodes[k].type!=hydro_sewer::JUNCTION)
            stop(p,pgc,where + "no manhole '" + id + "' in the network");

            covers[k] = q;
        }

        else
        if(kind=="grate")
        {
            if(!(ls>>plate>>keep) || plate<0.0 || keep<0.0 || keep>1.0)
            stop(p,pgc,where + "grate plate keep (least), plate >= 0 [m2], keep and least between 0 and 1");

            if(!(ls>>least))
            least = 0.0;

            if(least<0.0 || least>1.0)
            stop(p,pgc,where + "grate plate keep (least), plate >= 0 [m2], keep and least between 0 and 1");
        }

        else
        if(kind=="leaves")
        {
            string v;
            char *end = nullptr;

            if(!(ls>>v))
            stop(p,pgc,where + "leaves c or leaves file.asc");

            cover0 = strtod(v.c_str(),&end);

            if(*end!='\0')
            {
                cover0 = 0.0;
                cover_file = v;
            }

            if(!(cover0>=0.0))
            stop(p,pgc,where + "the cover with leaves is not negative");
        }

        else
        if(kind=="lift")
        {
            if(!(ls>>ulift>>hlift) || ulift<0.0 || hlift<0.0)
            stop(p,pgc,where + "lift u h, both >= 0");
        }

        else
        if(kind=="tree")
        {
            tree t;

            if(!(ls>>t.x>>t.y>>t.R>>t.c) || t.R<=0.0 || t.c<0.0)
            stop(p,pgc,where + "tree x y R c, R > 0, c >= 0");

            trees.push_back(t);
        }

        else
        if(kind=="river")
        {
            river q;

            if(!(ls>>id>>q.cell) || q.cell<0)
            stop(p,pgc,where + "river node cell [share], cell >= 0");

            if(!(ls>>q.share))
            q.share = 1.0;

            if(q.share<=0.0 || q.share>1.0)
            stop(p,pgc,where + "the share is above 0 and at most 1");

            q.node = net.find_node(id);

            if(q.node<0 || net.nodes[q.node].type==hydro_sewer::OUTFALL)
            stop(p,pgc,where + "no manhole or basin '" + id + "' in the network");

            if(p->R100!=2)
            stop(p,pgc,where + "a river comes from the catchment model, R 100 2");

            riv.push_back(q);
        }

        else
        stop(p,pgc,where + "'" + kind + "', known are inlet, cover, grate, leaves, lift, tree and river");
    }

    for(const river &q : riv)
    {
        double s = 0.0;

        for(const river &r : riv)
        if(r.cell==q.cell)
        s += r.share;

        if(fabs(s-1.0)>1.0e-6)
        stop(p,pgc,"hydro_sewer_inlets.dat: the shares of the river of cell " + to_string(q.cell) + " do not add up to 1");
    }
}

bool hydro_sflow_sewer::takes(int c) const
{
    for(const river &q : riv)
    if(q.cell==c)
    return true;

    return false;
}

int hydro_sflow_sewer::river_cell_max() const
{
    int m = -1;

    for(const river &q : riv)
    m = max(m,q.cell);

    return m;
}

void hydro_sflow_sewer::rivers(const vector<double> &Q, double f)
{
    for(const river &q : riv)
    net.nodes[q.node].q = 0.0;

    for(const river &q : riv)
    net.nodes[q.node].q += f*q.share*Q[q.cell];
}

array<double,5> hydro_sflow_sewer::volumes(ghostcell *pgc) const
{
    array<double,5> v = {net.volume(),net.Vin-Vriver,net.Vout,net.Vspill,-net.Vsurf};
    pgc->bcast_double(v.data(),5);
    return v;
}

void hydro_sflow_sewer::ini(lexer *p, fdm2D *b, ghostcell *pgc, const vector<pair<lexer*,fdm2D*>> &grids)
{
    gr = grids;

    string err;
    vector<string> notes;

    const int ok = net.read_inp("hydro_sewer.inp",err,notes) ? 1 : 0;

    if(pgc->globalimin(ok)==0)
    stop(p,pgc,"R 120 1: " + err);

    if(p->mpirank==0)
    for(const string &m : notes)
    cout<<"HYDRO sewer: "<<m<<endl;

    read_inlets(p,pgc);

    const int nn = (int)net.nodes.size();
    int nman = 0, nout = 0, nin = 0;

    // outfalls in the grid: the pipe ends in the cell
    for(int k=0;k<nn;++k)
    if(net.nodes[k].type==hydro_sewer::OUTFALL && net.nodes[k].placed)
    {
        // a river or a strait (an open section): the cells within its width of the mouth, one cell of a coarse grid next
        // to shallows cannot take it without piling it up
        double R = 0.0;

        for(const hydro_sewer::link &lk : net.links)
        if((lk.a==k || lk.b==k) && lk.type==hydro_sewer::PIPE
        && (lk.sec.type==hydro_sewer_section::RECT_OPEN || lk.sec.type==hydro_sewer_section::TRAPEZOIDAL))
        R = MAX(R,lk.sec.B + (lk.sec.s1 + lk.sec.s2)*lk.sec.H);

        const int s = surface_node(p,pgc,net.nodes[k].x,net.nodes[k].y,R);

        if(s<0)
        continue;

        ++nout;

        for(hydro_sewer::link &lk : net.links)
        {
            if(lk.a==k)
            lk.a = surf[s];

            if(lk.b==k)
            {
                lk.b = surf[s];
                lk.gate = lk.gate || net.nodes[k].gate;
            }
        }
    }

    // manholes
    for(int k=0;k<nn;++k)
    if(net.nodes[k].type==hydro_sewer::JUNCTION && net.nodes[k].placed)
    {
        const cover &c = covers[k];
        const int s = surface_node(p,pgc,net.nodes[k].x,net.nodes[k].y,0.5*c.D);

        if(s<0)
        continue;

        ++nman;
        hydro_sewer::link lk;
        lk.id = "cover_" + net.nodes[k].id;
        lk.type = hydro_sewer::OPENING;
        lk.a = surf[s];
        lk.b = k;
        lk.width = PI*c.D;
        lk.area = 0.25*PI*c.D*c.D;
        lk.cw = c.cw;
        lk.cd = c.cd;
        lk.lid = c.m/(1000.0*lk.area);
        lk.shut = c.m>0.0;
        net.links.push_back(lk);
        net.nodes[k].ground = 1.0e10;
    }

    // gullies
    for(const inlet &q : inlets)
    {
        const int s = surface_node(p,pgc,q.x,q.y,0.0);

        if(s<0)
        {
            if(p->mpirank==0)
            cout<<"!!! HYDRO sewer: the inlet at ("<<q.x<<", "<<q.y<<") is not in a fluid cell"<<endl;
            continue;
        }

        ++nin;
        hydro_sewer::link lk;
        lk.id = "inlet_" + to_string(nin);
        lk.type = hydro_sewer::OPENING;
        lk.a = surf[s];
        lk.b = q.node;
        lk.width = q.L*(1.0-q.blocked);
        lk.area = q.A*(1.0-q.blocked);
        lk.cw = cover().cw;
        lk.cd = cover().cd;
        lk.plate = q.plate;
        lk.keep = q.keep;
        lk.least = q.least;
        gully_x.push_back(q.x);
        gully_y.push_back(q.y);
        gully.push_back((int)net.links.size());
        net.links.push_back(lk);
    }
    Vin.assign(gully.size(),0.0);
    nopen = nman + nin;

    // the sewers of a whole town: pipes with no end in the grid in longer segments
    double heads = 0.0;

    for(const hydro_sewer::link &lk : net.links)
    if(lk.type==hydro_sewer::PIPE)
    heads += ceil(lk.L/net.dx);

    if(heads>20000.0)
    {
        vector<char> near(net.nodes.size(),0);

        for(const hydro_sewer::link &lk : net.links)
        if(lk.type==hydro_sewer::OPENING)
        near[lk.b] = 1;

        for(hydro_sewer::link &lk : net.links)
        if(lk.type==hydro_sewer::PIPE)
        lk.distant = !near[lk.a] && !near[lk.b] && net.nodes[lk.a].type!=hydro_sewer::SURFACE && net.nodes[lk.b].type!=hydro_sewer::SURFACE;
    }

    const int iok = net.ini(err) ? 1 : 0;

    if(pgc->globalimin(iok)==0)
    stop(p,pgc,err);

    if(surf.empty())
    stop(p,pgc,"R 120 1: no manhole, inlet or outfall lies in the grid (COORDINATES of hydro_sewer.inp are world coordinates)");

    const int ns = (int)surf.size();
    buf.assign(4*ns,0.0);
    dV.assign(3*ns+3,0.0);
    drawn.assign(ns,0);
    avail.assign(cells.size(),0.0);
    area.assign(cells.size(),0.0);
    net.t = p->simtime;

    // the rims against the levels of the network file
    for(const cell &c : cells)
    {
        buf[c.s] += c.A;
        buf[ns+c.s] += gr[c.g].second->bed(c.i,c.j)*c.A;
    }
    pgc->globalsum(buf.data(),3*ns);

    int below = 0, npipe = 0;
    string buried;

    for(const hydro_sewer::link &lk : net.links)
    {
        if(lk.type==hydro_sewer::PIPE)
        ++npipe;

        for(int s=0;s<ns;++s)
        if(lk.type==hydro_sewer::PIPE && ((lk.a==surf[s] && buf[ns+s]/buf[s]>lk.za+lk.sec.H) || (lk.b==surf[s] && buf[ns+s]/buf[s]>lk.zb+lk.sec.H)))
        buried += " " + lk.id;

        for(int s=0;s<ns;++s)
        if(lk.type==hydro_sewer::OPENING && lk.a==surf[s] && buf[ns+s]/buf[s]<net.nodes[lk.b].z)
        ++below;
    }

    // leaves on the ground
    if(cover0>0.0 || !cover_file.empty() || !trees.empty())
    {
        hydro_raster map;
        const int rok = cover_file.empty() || map.read(cover_file,err) ? 1 : 0;

        if(pgc->globalimin(rok)==0)
        stop(p,pgc,"leaves: " + err);

        if(p->geo_curv==1 || pgc->globalimax((int)gr.size())>1)
        stop(p,pgc,"leaves need one Cartesian grid");

        vector<hydro_sflow_leaves::tree> tr;

        for(const tree &t : trees)
        tr.push_back({t.x,t.y,t.R,t.c});

        leaves = new hydro_sflow_leaves(p);
        leaves->ulift = ulift;
        leaves->hlift = hlift;
        leaves->ini(p,b,pgc,cover0,cover_file.empty() ? nullptr : &map,tr);
        Lstart = Lground = leaves->total(p,pgc,leaves->G);
    }

    if(p->mpirank==0)
    {
        if(leaves!=nullptr)
        {
            cout<<"HYDRO sewer: "<<Lstart<<" m2 of leaves on the ground"<<endl;
            mkdir("./REEF3D_SFLOW_Log",0777);

            if(reefckpt_open(lout,"./REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Leaves.dat",p->I45))
            lout<<"# REEF3D::HYDRO leaves, leaf area [m2]; error = sum - sum at the start; gullies: number with less than half and less than a fifth of the grate free"<<endl
                <<"# time [s] \t ground \t moving \t on_grates \t into_pipes \t left_grid \t error \t half_blocked \t blocked"<<endl;
        }

        cout<<"HYDRO sewer: "<<nn<<" nodes, "<<npipe<<" pipes, "<<net.unknowns()<<" heads; in the grid: "<<nman<<" manholes, "
            <<nin<<" inlets, "<<nout<<" outfalls"<<endl;

        if(below>0)
        cout<<"!!! HYDRO sewer: "<<below<<" manholes or inlets have the bed of SFLOW below the invert of their node: check the"
            <<" vertical datum"<<endl;

        if(!buried.empty())
        cout<<"!!! HYDRO sewer: the bed of SFLOW lies above the crown of the pipe at the outfall of"<<buried<<": is the outfall on land?"<<endl;

        mkdir("./REEF3D_SFLOW_Log",0777);

        if(reefckpt_open(bout,"./REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Sewer-Budget.dat",p->I45))
        {
        bout<<"# REEF3D::HYDRO sewer network, cumulative volumes [m3] since the start; error = stored - stored(0) - (from surface - to surface + inflow) + outflow + spill"<<endl;
        bout<<"# time [s] \t from_surface \t to_surface \t inflow \t outflow \t spill \t stored \t error \t covers_off"<<endl;
        }
    }
}

void hydro_sflow_sewer::step(lexer *p, fdm2D *b, ghostcell *pgc, double &up, double &down)
{
    const int ns = (int)surf.size();
    const double wd = p->A244;

    // the leaves with the water of the step
    if(leaves!=nullptr)
    {
        vector<char> d((size_t)p->knox*p->knoy,0);

        for(const cell &c : cells)
        if(drawn[c.s])
        d[(size_t)c.i*p->knoy+c.j] = 1;

        leaves->step(p,b,pgc,d);
    }

    // the water of the cells above A 244
    fill(buf.begin(),buf.end(),0.0);

    for(size_t q=0;q<cells.size();++q)
    {
        const cell &c = cells[q];
        fdm2D *bg = gr[c.g].second;

        // subgrid bathymetry (A 237 1): the area under water, and the bed that gives the level of the cell with it
        double A = c.A, z = bg->bed(c.i,c.j);

        if(bg->sg!=nullptr)
        {
        const double e = bg->sg->level(c.i,c.j,bg->WL(c.i,c.j));
        A *= bg->sg->share(c.i,c.j,e);
        z = e + p->wd - bg->WL(c.i,c.j)*c.A/A;
        }

        area[q] = A;
        avail[q] = bg->sg!=nullptr ? MAX(bg->WL(c.i,c.j)*c.A - wd*A,0.0) : MAX(bg->WL(c.i,c.j)-wd,0.0)*c.A;
        buf[c.s] += A;
        buf[ns+c.s] += (wd+z)*A;
        buf[2*ns+c.s] += avail[q];

        if(leaves!=nullptr)
        buf[3*ns+c.s] += leaves->M(c.i,c.j)*c.A;
    }
    pgc->globalsum(buf.data(),4*ns);

    if(p->mpirank==0)
    {
        for(int s=0;s<ns;++s)
        net.set_surface(surf[s],buf[s],buf[ns+s]/buf[s],buf[2*ns+s]);

        // the rims lie on the bed, which can move
        for(hydro_sewer::link &lk : net.links)
        if(lk.type==hydro_sewer::OPENING)
        lk.za = net.nodes[lk.a].z;

        net.t = p->simtime;
        net.step(p->dt);

        for(const river &q : riv)
        {
            bool first = true;

            for(const river *r=&riv[0]; r!=&q; ++r)
            first = first && r->node!=q.node;

            if(first)
            Vriver += net.nodes[q.node].q*p->dt;
        }

        up = down = 0.0;

        for(int s=0;s<ns;++s)
        {
            dV[s] = MAX(net.surface_volume(surf[s]),0.0) - buf[2*ns+s];
            (dV[s]>0.0 ? up : down) += fabs(dV[s]);
        }
        dV[ns] = up;
        dV[ns+1] = down;
        dV[ns+2] = net.converged ? 1.0 : 0.0;

        for(size_t q=0;q<gully.size();++q)
        Vin[q] += MAX(net.links[gully[q]].vol,0.0);

        if(leaves!=nullptr)
        leaves_down(ns);
    }
    pgc->bcast_double(dV.data(),3*ns+3);

    if(dV[ns+2]<0.5)
    stop(p,pgc,"the iteration of the pipe network does not converge");

    up = dV[ns];
    down = dV[ns+1];
    Vup += up;
    Vdown += down;

    if(leaves!=nullptr)
    {
        // taken from the leaves in motion of the cells, given back over them
        for(size_t q=0;q<cells.size();++q)
        {
        const cell &c = cells[q];
        leaves->M(c.i,c.j) = leaves->M(c.i,c.j)*(1.0-dV[ns+3+c.s]) + dV[2*ns+3+c.s]/buf[c.s]*(area[q]/c.A);
        }

        for(int s=0;s<ns;++s)
        drawn[s] = dV[ns+3+s]>0.0 ? 1 : 0;

        Lground = leaves->total(p,pgc,leaves->G);
        Lmoving = leaves->total(p,pgc,leaves->M);
        Lout = leaves->Lout;
    }

    // back to the cells
    for(size_t q=0;q<cells.size();++q)
    {
        const cell &c = cells[q];
        fdm2D *bg = gr[c.g].second;
        slice &L = bg->hydro->L;
        const double v = dV[c.s], WL0 = bg->WL(c.i,c.j);

        if(v==0.0)
        continue;

        // taken in proportion to the water of the cells, given as an even depth
        const double dh = v<0.0 ? MAX(v/buf[2*ns+c.s],-1.0)*avail[q]/c.A : v/buf[c.s]*(area[q]/c.A);

        bg->WL(c.i,c.j) = WL0 + dh;
        bg->eta(c.i,c.j) = bg->sg!=nullptr ? bg->sg->level(c.i,c.j,bg->WL(c.i,c.j)) : bg->WL(c.i,c.j) - bg->depth(c.i,c.j);
        L(c.i,c.j) -= dh;

        if(dh<0.0)
        {
            const double f = bg->WL(c.i,c.j)/WL0;
            bg->UH(c.i,c.j) *= f;
            bg->VH(c.i,c.j) *= f;
            bg->WH(c.i,c.j) *= f;
        }
    }

    if(p->mpi_size>1)
    for(slice *f : {(slice*)&b->UH,(slice*)&b->VH,(slice*)&b->WH})
    {
        pgc->gcslparax(p,*f,4);
        pgc->gcslparacox(p,*f,10);
    }
}

// rank 0: the leaves that go down the openings of every surface node with its water (dV[ns+3+s]: the share of its leaves in
// motion), and those that come off the grates with rising water (dV[2 ns+3+s] [m2])
void hydro_sflow_sewer::leaves_down(int ns)
{
    vector<int> node(net.nodes.size(),-1);
    vector<double> down(ns,0.0);

    for(int s=0;s<ns;++s)
    {
        node[surf[s]] = s;
        dV[ns+3+s] = dV[2*ns+3+s] = 0.0;
    }

    for(hydro_sewer::link &lk : net.links)
    if(lk.type==hydro_sewer::OPENING)
    {
        const int s = node[lk.a];

        if(lk.vol>0.0)
        down[s] += lk.vol;

        if(lk.vol<0.0 && lk.caught>0.0)
        {
            dV[2*ns+3+s] += lk.caught;
            lk.caught = 0.0;
        }
    }

    for(int s=0;s<ns;++s)
    if(down[s]>0.0)
    dV[ns+3+s] = MIN(down[s]/MAX(buf[2*ns+s],1.0e-20),1.0);

    for(size_t l=0;l<net.links.size();++l)
    {
        const hydro_sewer::link &lk = net.links[l];

        if(lk.type==hydro_sewer::OPENING && lk.vol>0.0)
        {
            const int s = node[lk.a];
            net.catch_leaves((int)l,dV[ns+3+s]*buf[3*ns+s]*lk.vol/down[s]);
        }
    }
}

void hydro_sflow_sewer::output(lexer *p, bool due)
{
    if(p->mpirank!=0)
    return;

    if(due && leaves!=nullptr)
    {
        double on = 0.0, in = 0.0;
        int half = 0, shut = 0;

        for(const hydro_sewer::link &lk : net.links)
        if(lk.type==hydro_sewer::OPENING)
        {
            const double f = hydro_sewer::free_share(lk);
            on += lk.caught;
            in += lk.passed;
            half += f<0.5 ? 1 : 0;
            shut += f<0.2 ? 1 : 0;
        }

        lout<<setprecision(10)<<p->simtime<<" \t "<<Lground<<" \t "<<Lmoving<<" \t "<<on<<" \t "<<in<<" \t "<<Lout<<" \t "
            <<Lground+Lmoving+on+in+Lout-Lstart<<" \t "<<half<<" \t "<<shut<<endl;
    }

    if(due)
    {
        int off = 0;

        for(const hydro_sewer::link &lk : net.links)
        if(lk.type==hydro_sewer::OPENING && lk.lid>0.0 && !lk.shut)
        ++off;

        bout<<setprecision(10)<<p->simtime<<" \t "<<Vdown<<" \t "<<Vup<<" \t "<<net.Vin<<" \t "<<net.Vout<<" \t "<<net.Vspill
            <<" \t "<<net.volume()<<" \t "<<net.error()<<" \t "<<off<<endl;
    }

    if(p->count%p->P12==0)
    cout<<"sewer: from surface "<<setprecision(5)<<Vdown<<" m3, to surface "<<Vup<<" m3, outflow "<<net.Vout<<" m3, stored "
        <<net.volume()<<" m3, error "<<net.error()<<" m3"<<endl;

    if(p->P10>0 && ((p->P182>0.0 && p->simtime>=tvtk-1.0e-9) || (p->P182<=0.0 && p->P181>0 && p->count%p->P181==0)))
    {
        print_vtk(p);
        print_nodes(p);
        print_inlets(p);
        print_links(p);

        while(p->P182>0.0 && tvtk<=p->simtime+1.0e-9)
        tvtk += p->P182;
    }
}

// the pipes as lines between the nodes (legacy VTK, world coordinates as the network file)
void hydro_sflow_sewer::print_vtk(lexer *p)
{
    mkdir("./REEF3D_SFLOW_Sewer",0777);

    ostringstream name;
    name<<"./REEF3D_SFLOW_Sewer/REEF3D-SFLOW-Sewer-"<<setw(6)<<setfill('0')<<nvtk++<<".vtk";
    ofstream f(name.str());

    vector<int> id(net.nodes.size(),-1), nd, pp;

    for(size_t k=0;k<net.links.size();++k)
    if(net.links[k].type!=hydro_sewer::OPENING)
    pp.push_back((int)k);

    for(size_t k=0;k<net.nodes.size();++k)
    {
        id[k] = (int)nd.size();
        nd.push_back((int)k);
    }

    f<<"# vtk DataFile Version 3.0\nREEF3D::HYDRO sewer t "<<p->simtime<<"\nASCII\nDATASET POLYDATA\nPOINTS "<<nd.size()<<" double\n";
    f<<setprecision(10);

    for(int k : nd)
    f<<net.nodes[k].x<<" "<<net.nodes[k].y<<" "<<net.nodes[k].z<<"\n";

    f<<"LINES "<<pp.size()<<" "<<3*pp.size()<<"\n";

    for(int k : pp)
    f<<"2 "<<id[net.links[k].a]<<" "<<id[net.links[k].b]<<"\n";

    f<<"CELL_DATA "<<pp.size()<<"\nSCALARS discharge double 1\nLOOKUP_TABLE default\n";

    for(int k : pp)
    f<<net.links[k].Q<<"\n";

    f<<"SCALARS filling double 1\nLOOKUP_TABLE default\n";

    for(int k : pp)
    f<<(net.links[k].type==hydro_sewer::PIPE ? net.pipe_depth(k,0.5)/net.links[k].sec.H : 0.0)<<"\n";

    f<<"POINT_DATA "<<nd.size()<<"\nSCALARS depth double 1\nLOOKUP_TABLE default\n";

    for(int k : nd)
    f<<MAX(net.nodes[k].eta-net.nodes[k].z,0.0)<<"\n";
}

void hydro_sflow_sewer::print_nodes(lexer *p) const
{
    ofstream f("./REEF3D_SFLOW_Sewer/REEF3D-SFLOW-Sewer-Nodes.dat");

    vector<double> back(net.nodes.size(),0.0);

    for(const hydro_sewer::link &lk : net.links)
    if(lk.type==hydro_sewer::OPENING)
    back[lk.b] += lk.back;

    f<<"# REEF3D::HYDRO sewer, t = "<<p->simtime<<" s; head and depth [m], peak since the start, spill at the ground of the network file [m3] (nodes outside the grid), water that came up to the surface through the manholes and gullies of the node [m3]"<<endl;
    f<<"# node \t x \t y \t invert \t head \t depth \t peak_head \t peak_depth \t spill \t came_up"<<endl;

    for(size_t k=0;k<net.nodes.size();++k)
    if(const hydro_sewer::node &nd = net.nodes[k]; nd.type==hydro_sewer::JUNCTION || nd.type==hydro_sewer::STORAGE)
    f<<nd.id<<" \t "<<setprecision(10)<<nd.x<<" \t "<<nd.y<<" \t "<<nd.z<<" \t "<<nd.eta<<" \t "<<nd.eta-nd.z<<" \t "<<nd.etamax
     <<" \t "<<nd.etamax-nd.z<<" \t "<<nd.Vspill<<" \t "<<back[k]<<"\n";
}

void hydro_sflow_sewer::print_links(lexer *p) const
{
    static const char *name[] = {"pipe","weir","orifice","opening","pump","outlet"};
    ofstream f("./REEF3D_SFLOW_Sewer/REEF3D-SFLOW-Sewer-Links.dat");

    f<<"# REEF3D::HYDRO sewer, t = "<<p->simtime<<" s; length, height [m], discharge now, peak since the start and of the full pipe at its slope (0: no slope) [m3/s], time a pipe was full at both ends [s]"<<endl;
    f<<"# link \t type \t from \t to \t length \t height \t discharge \t peak \t full \t time_full"<<endl;

    for(size_t l=0;l<net.links.size();++l)
    if(const hydro_sewer::link &lk = net.links[l]; lk.type!=hydro_sewer::OPENING)
    f<<lk.id<<" \t "<<name[lk.type]<<" \t "<<net.nodes[lk.a].id<<" \t "<<net.nodes[lk.b].id<<" \t "<<setprecision(8)<<lk.L<<" \t "<<lk.sec.H
     <<" \t "<<lk.Q<<" \t "<<lk.Qmax<<" \t "<<net.full_discharge((int)l)<<" \t "<<lk.tfull<<"\n";
}

void hydro_sflow_sewer::print_inlets(lexer *p) const
{
    ofstream f("./REEF3D_SFLOW_Sewer/REEF3D-SFLOW-Sewer-Inlets.dat");

    f<<"# REEF3D::HYDRO sewer, t = "<<p->simtime<<" s; water that went down [m3], leaf area on the grate and gone into the pipe [m2], free share of the grate"<<endl;
    f<<"# inlet \t x \t y \t node \t water \t leaves_on_grate \t leaves_into_pipe \t free"<<endl;

    for(size_t q=0;q<gully.size();++q)
    {
        const hydro_sewer::link &lk = net.links[gully[q]];
        f<<q+1<<" \t "<<setprecision(10)<<gully_x[q]<<" \t "<<gully_y[q]<<" \t "<<net.nodes[lk.b].id<<" \t "<<Vin[q]<<" \t "<<lk.caught
         <<" \t "<<lk.passed<<" \t "<<hydro_sewer::free_share(lk)<<"\n";
    }
}

void hydro_sflow_sewer::ckpt_state(ghostcell *pgc, vector<double> &v)
{
    net.get_state(v);
    v.push_back(Vdown);
    v.push_back(Vup);
    v.push_back(tvtk);
    v.push_back(nvtk);
    v.push_back(Lstart);
    v.push_back(leaves!=nullptr ? leaves->Lout : 0.0);
    v.push_back(Vriver);
    v.insert(v.end(),Vin.begin(),Vin.end());

    for(char c : drawn)
    v.push_back(c);

    pgc->bcast_double(v.data(),(int)v.size());
}

bool hydro_sflow_sewer::ckpt_restore(const vector<double> &v)
{
    const size_t own = 7 + Vin.size() + drawn.size();

    if(v.size()<own)
    return false;

    const size_t m = v.size()-own;

    if(!net.set_state(vector<double>(v.begin(),v.begin()+m)))
    return false;

    Vdown = v[m];
    Vup = v[m+1];
    tvtk = v[m+2];
    nvtk = (int)lround(v[m+3]);
    Lstart = v[m+4];
    Vriver = v[m+6];

    if(leaves!=nullptr)
    leaves->Lout = v[m+5];

    for(size_t q=0;q<Vin.size();++q)
    Vin[q] = v[m+7+q];

    for(size_t s=0;s<drawn.size();++s)
    drawn[s] = v[m+7+Vin.size()+s]>0.5 ? 1 : 0;

    return true;
}
