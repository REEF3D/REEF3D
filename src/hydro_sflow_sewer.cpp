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
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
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
    p->XYin(x,y);

    vector<pair<int,int>> own;
    int ci,cj;

    auto fluid = [&](int a, int c) { return p->flagslice4[(a-p->imin)*p->jmax + (c-p->jmin)]>0; };

    if(p->geo_cell(x,y,ci,cj) && fluid(ci,cj))
    own.push_back({ci,cj});

    if(pgc->globalisum((int)own.size())==0)
    return -1;

    if(R>0.0)
    for(int a=0;a<p->knox;++a)
    for(int c=0;c<p->knoy;++c)
    {
        const double xc = p->geo_curv==1 ? p->XC2D[(a-p->imin)*p->jmax + (c-p->jmin)] : p->XP[a+p->marge];
        const double yc = p->geo_curv==1 ? p->YC2D[(a-p->imin)*p->jmax + (c-p->jmin)] : p->YP[c+p->marge];

        if((xc-x)*(xc-x)+(yc-y)*(yc-y)<=R*R && fluid(a,c) && find(own.begin(),own.end(),make_pair(a,c))==own.end())
        own.push_back({a,c});
    }

    // the surface node that has one of the cells already
    int s = -1;

    for(const auto &o : own)
    for(const cell &c : cells)
    if(c.i==o.first && c.j==o.second)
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
        there = there || (c.i==o.first && c.j==o.second);

        if(!there)
        cells.push_back({s,o.first,o.second,p->cellarea(o.first,o.second)});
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

            q.node = id=="*" ? -1 : net.find_node(id);

            if(id=="*")
            {
                double best = 1.0e300;

                for(size_t k=0;k<net.nodes.size();++k)
                if(net.nodes[k].type==hydro_sewer::JUNCTION)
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
        stop(p,pgc,where + "'" + kind + "', known are inlet and cover");
    }
}

void hydro_sflow_sewer::ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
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
    if(net.nodes[k].type==hydro_sewer::OUTFALL)
    {
        const int s = surface_node(p,pgc,net.nodes[k].x,net.nodes[k].y,0.0);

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
    if(net.nodes[k].type==hydro_sewer::JUNCTION)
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
        net.links.push_back(lk);
    }

    const int iok = net.ini(err) ? 1 : 0;

    if(pgc->globalimin(iok)==0)
    stop(p,pgc,err);

    if(surf.empty())
    stop(p,pgc,"R 120 1: no manhole, inlet or outfall lies in the grid (COORDINATES of hydro_sewer.inp are world coordinates)");

    const int ns = (int)surf.size();
    buf.assign(3*ns,0.0);
    dV.assign(ns+3,0.0);
    avail.assign(cells.size(),0.0);
    net.t = p->simtime;

    // the rims against the levels of the network file
    for(const cell &c : cells)
    {
        buf[c.s] += c.A;
        buf[ns+c.s] += b->bed(c.i,c.j)*c.A;
    }
    pgc->globalsum(buf.data(),3*ns);

    int below = 0, npipe = 0;

    for(const hydro_sewer::link &lk : net.links)
    {
        if(lk.type==hydro_sewer::PIPE)
        ++npipe;

        for(int s=0;s<ns;++s)
        if(lk.type==hydro_sewer::OPENING && lk.a==surf[s] && buf[ns+s]/buf[s]<net.nodes[lk.b].z)
        ++below;
    }

    if(p->mpirank==0)
    {
        cout<<"HYDRO sewer: "<<nn<<" nodes, "<<npipe<<" pipes, "<<net.unknowns()<<" heads; in the grid: "<<nman<<" manholes, "
            <<nin<<" inlets, "<<nout<<" outfalls"<<endl;

        if(below>0)
        cout<<"!!! HYDRO sewer: "<<below<<" manholes or inlets have the bed of SFLOW below the invert of their node: check the"
            <<" vertical datum"<<endl;

        mkdir("./REEF3D_SFLOW_Log",0777);

        if(reefckpt_open(bout,"./REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Sewer-Budget.dat",p->I45))
        {
        bout<<"# REEF3D::HYDRO sewer network, cumulative volumes [m3] since the start; error = stored - stored(0) - (from surface - to surface + inflow) + outflow + spill"<<endl;
        bout<<"# time [s] \t from_surface \t to_surface \t inflow \t outflow \t spill \t stored \t error \t covers_off"<<endl;
        }
    }
}

void hydro_sflow_sewer::step(lexer *p, fdm2D *b, ghostcell *pgc, slice &L, double &up, double &down)
{
    const int ns = (int)surf.size();
    const double wd = p->A244;

    // the water of the cells above A 244
    fill(buf.begin(),buf.end(),0.0);

    for(size_t q=0;q<cells.size();++q)
    {
        const cell &c = cells[q];
        avail[q] = MAX(b->WL(c.i,c.j)-wd,0.0)*c.A;
        buf[c.s] += c.A;
        buf[ns+c.s] += (wd+b->bed(c.i,c.j))*c.A;
        buf[2*ns+c.s] += avail[q];
    }
    pgc->globalsum(buf.data(),3*ns);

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

        up = down = 0.0;

        for(int s=0;s<ns;++s)
        {
            dV[s] = MAX(net.surface_volume(surf[s]),0.0) - buf[2*ns+s];
            (dV[s]>0.0 ? up : down) += fabs(dV[s]);
        }
        dV[ns] = up;
        dV[ns+1] = down;
        dV[ns+2] = net.converged ? 1.0 : 0.0;
    }
    pgc->bcast_double(dV.data(),ns+3);

    if(dV[ns+2]<0.5)
    stop(p,pgc,"the iteration of the pipe network does not converge");

    up = dV[ns];
    down = dV[ns+1];
    Vup += up;
    Vdown += down;

    // back to the cells
    for(size_t q=0;q<cells.size();++q)
    {
        const cell &c = cells[q];
        const double v = dV[c.s], WL0 = b->WL(c.i,c.j);

        if(v==0.0)
        continue;

        // taken in proportion to the water of the cells, given as an even depth
        const double dh = v<0.0 ? MAX(v/buf[2*ns+c.s],-1.0)*avail[q]/c.A : v/buf[c.s];

        b->WL(c.i,c.j) = WL0 + dh;
        b->eta(c.i,c.j) = b->WL(c.i,c.j) - b->depth(c.i,c.j);
        L(c.i,c.j) -= dh;

        if(dh<0.0)
        {
            const double f = b->WL(c.i,c.j)/WL0;
            b->UH(c.i,c.j) *= f;
            b->VH(c.i,c.j) *= f;
            b->WH(c.i,c.j) *= f;
        }
    }

    if(p->mpi_size>1)
    for(slice *f : {(slice*)&b->UH,(slice*)&b->VH,(slice*)&b->WH})
    {
        pgc->gcslparax(p,*f,4);
        pgc->gcslparacox(p,*f,10);
    }
}

void hydro_sflow_sewer::output(lexer *p, bool due)
{
    if(p->mpirank!=0)
    return;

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

    f<<"# REEF3D::HYDRO sewer, t = "<<p->simtime<<" s; head and depth [m], peak since the start, spill at the ground of the network file [m3] (nodes outside the grid)"<<endl;
    f<<"# node \t x \t y \t invert \t head \t depth \t peak_head \t peak_depth \t spill"<<endl;

    for(const hydro_sewer::node &nd : net.nodes)
    if(nd.type==hydro_sewer::JUNCTION || nd.type==hydro_sewer::STORAGE)
    f<<nd.id<<" \t "<<setprecision(10)<<nd.x<<" \t "<<nd.y<<" \t "<<nd.z<<" \t "<<nd.eta<<" \t "<<nd.eta-nd.z<<" \t "<<nd.etamax
     <<" \t "<<nd.etamax-nd.z<<" \t "<<nd.Vspill<<"\n";
}

void hydro_sflow_sewer::ckpt_state(ghostcell *pgc, vector<double> &v)
{
    net.get_state(v);
    v.push_back(Vdown);
    v.push_back(Vup);
    v.push_back(tvtk);
    v.push_back(nvtk);
    pgc->bcast_double(v.data(),(int)v.size());
}

bool hydro_sflow_sewer::ckpt_restore(const vector<double> &v)
{
    if(v.size()<4)
    return false;

    const size_t m = v.size()-4;

    if(!net.set_state(vector<double>(v.begin(),v.begin()+m)))
    return false;

    Vdown = v[m];
    Vup = v[m+1];
    tvtk = v[m+2];
    nvtk = (int)lround(v[m+3]);
    return true;
}
