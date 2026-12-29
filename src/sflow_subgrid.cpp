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


#include"sflow_subgrid.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"hydro_raster.h"
#include"si_eta2D.h"
#include"solver2D.h"
#include<cmath>
#include<fstream>
#include<functional>
#include<iomanip>
#include<iostream>
#include<sys/stat.h>

using namespace std;

bool sflow_subgrid::on(const lexer *p)
{
    return p->A10==2 && p->A237==1;
}

void sflow_subgrid::stop(lexer *p, ghostcell *pgc, const string &s) const
{
    if(p->mpirank==0)
    cout<<endl<<"!!! SFLOW subgrid bathymetry (A 237 1): "<<s<<" !!!"<<endl<<endl;

    pgc->final(true);
    exit(1);
}

sflow_subgrid::sflow_subgrid(lexer *p, fdm2D *b, ghostcell *pgc) : emax(p), nx(p->knox), ny(p->knoy), wd(0.0), react(p), r(p), ek(p)
{
    if(p->A226!=1)
    stop(p,pgc,"the semi-implicit step (A 210 11/12/13) is needed");

    if(p->A220!=0)
    stop(p,pgc,"hydrostatic only (A 220 0)");

    if(p->G1>0)
    stop(p,pgc,"not with mesh refinement (G 1)");

    if(p->S10>0 || p->N60>0 || p->j_dir==0 || p->W120>0 || p->W150>0)
    stop(p,pgc,"not with sediment (S 10), the device (N 60), the rheology core, slides and one cell in y");

    // SEASTATE (A 750 1, 2): the wave force on the faces (sflow_momentum_SI::sub_wave); not the wave groups (A 770 1)
    if((p->A750>0 && p->A770==1) || p->X10>0 || p->A380>0)
    stop(p,pgc,"not with SEASTATE surfbeat (A 770 1), floating bodies and ice");

    // B 90 for the open edges of the tide alone (B 520 methods 3-6), no wave generation, no zones that relax the flow
    bool waves = p->B90>0 && (p->B92>0 || p->B98>0 || p->B99>0 || p->B60>0);

    for(int q=0; q<p->B520; ++q)
    waves = waves || p->B520_method[q]<3;

    if(waves || p->B524>0)
    stop(p,pgc,"not with waves, relaxation zones and beaches; tide and surge at the open edges (B 520 methods 3-6) without waves (B 92 0) and without B 60 next to B 90");

    hydro_raster ras;
    string err;

    if(!ras.read("subgrid-topo.asc",err))
    stop(p,pgc,err);

    build(p,b,ras);
    pgc->gcsl_start4(p,b->bed,50);

    const double part = pgc->globalsum(double(miss))/max(pgc->globalsum(double(all)),1.0);

    if(p->mpirank==0)
    {
    cout<<"SFLOW subgrid bathymetry: raster "<<ras.nc<<" x "<<ras.nr<<", "<<ras.dx<<" m";

    if(part>0.0)
    cout<<", "<<setprecision(3)<<100.0*part<<" % of the points without data (bed of the grid)";

    cout<<endl;
    }
}

sflow_subgrid::sflow_subgrid(lexer *p, fdm2D *b, const hydro_raster &ras, double wd0) : emax(p), nx(p->knox), ny(p->knoy), wd(wd0), react(p), r(p), ek(p)
{
    // a block of a multi-block grid (sflow_amr::blocks_ini), on its rank alone
    build(p,b,ras);

    for(int a=-1; a<=nx; ++a)
    for(int c=-1; c<=ny; ++c)
    b->depth(a,c) = wd - b->bed(a,c);
}

void sflow_subgrid::build(lexer *p, fdm2D *b, const hydro_raster &ras)
{
    miss = all = 0;

    // curvilinear grid: a point on the edge of two raster cells takes the same one from every block and rank (the points of
    // a face or a cell come from its nodes in the order of the grid that asks)
    const bool cv = p->geo_curv==1;
    const double tx = cv ? 1.0e-6*ras.dx : 0.0, ty = cv ? 1.0e-6*ras.dy : 0.0;

    // the level of a point of the raster
    auto at = [&](double x, double y, double &z)
    {
        p->XYout(x,y);
        return ras.at(x+tx,y+ty,z);
    };

    auto count = [](double len, double d) {return min(max(int(ceil(len/d-1.0e-6)),1),200);};
    auto node = [&](int a, int c, double &x, double &y) {x = p->XN2D[p->nij(a,c)]; y = p->YN2D[p->nij(a,c)];};
    auto dist = [](double x1, double y1, double x2, double y2) {return sqrt((x2-x1)*(x2-x1)+(y2-y1)*(y2-y1));};
    const double dr = min(ras.dx,ras.dy);

    vector<double> s;

    for(int a=-1; a<=nx; ++a)
    for(int c=-1; c<=ny; ++c)
    {
        const double x0 = p->XN[a+marge], y0 = p->YN[c+marge], dx = p->DXN[a+marge], dy = p->DYN[c+marge];
        int ma = count(dx,ras.dx), mc = count(dy,ras.dy);
        double X[4] = {0.0,0.0,0.0,0.0}, Y[4] = {0.0,0.0,0.0,0.0};
        s.clear();

        // curvilinear cell: points at equal bilinear coordinates between its four nodes
        if(cv)
        {
        node(a,c,X[0],Y[0]);
        node(a+1,c,X[1],Y[1]);
        node(a+1,c+1,X[2],Y[2]);
        node(a,c+1,X[3],Y[3]);
        ma = count(max(dist(X[0],Y[0],X[1],Y[1]),dist(X[3],Y[3],X[2],Y[2])),dr);
        mc = count(max(dist(X[0],Y[0],X[3],Y[3]),dist(X[1],Y[1],X[2],Y[2])),dr);
        }

        for(int u=0; u<ma; ++u)
        for(int v=0; v<mc; ++v)
        {
            double z;
            const int in = (a>=0 && a<nx && c>=0 && c<ny) ? 1 : 0;
            all += in;

            double x = x0+(u+0.5)*dx/ma, y = y0+(v+0.5)*dy/mc;

            if(cv)
            {
            const double f = (u+0.5)/ma, h = (v+0.5)/mc;
            x = (1.0-f)*(1.0-h)*X[0] + f*(1.0-h)*X[1] + f*h*X[2] + (1.0-f)*h*X[3];
            y = (1.0-f)*(1.0-h)*Y[0] + f*(1.0-h)*Y[1] + f*h*Y[2] + (1.0-f)*h*Y[3];
            }

            if(!at(x,y,z))
            {
            z = b->bed(a,c);
            miss += in;
            }

            s.push_back(z);
        }

        cells.add(s);
    }

    // faces: at each point the higher one of the values half a raster cell to its two sides
    for(int dir=1; dir<=2; ++dir)
    for(int a=(dir==1 ? -1 : 0); a<nx; ++a)
    for(int c=(dir==2 ? -1 : 0); c<ny; ++c)
    {
        const double len = dir==1 ? p->DYN[c+marge] : p->DXN[a+marge];
        int m = count(len,dir==1 ? ras.dy : ras.dx);
        double X1 = 0.0, Y1 = 0.0, X2 = 0.0, Y2 = 0.0, L = 1.0;
        s.clear();

        if(cv)
        {
        node(dir==1 ? a+1 : a,dir==1 ? c : c+1,X1,Y1);
        node(a+1,c+1,X2,Y2);
        L = max(dist(X1,Y1,X2,Y2),1.0e-20);
        m = count(L,dr);
        }

        for(int u=0; u<m; ++u)
        {
            const double t = (u+0.5)*len/m;
            double x = dir==1 ? p->XN[a+1+marge] : p->XN[a+marge]+t;
            double y = dir==1 ? p->YN[c+marge]+t : p->YN[c+1+marge];
            double hx = dir==1 ? 0.5*ras.dx : 0.0, hy = dir==2 ? 0.5*ras.dy : 0.0;

            if(cv)
            {
            const double f = (u+0.5)/m;
            x = (1.0-f)*X1 + f*X2;
            y = (1.0-f)*Y1 + f*Y2;
            hx = 0.5*dr*(Y2-Y1)/L;
            hy = 0.5*dr*(X1-X2)/L;
            }

            double z1, z2;
            const bool o1 = at(x-hx,y-hy,z1), o2 = at(x+hx,y+hy,z2);
            const double zg = max(b->bed(a,c),b->bed(dir==1 ? a+1 : a,dir==2 ? c+1 : c));
            s.push_back(o1 && o2 ? max(z1,z2) : (o1 ? z1 : (o2 ? z2 : zg)));
        }

        (dir==1 ? fx : fy).add(s);
    }

    // the bed of the grid: the mean of the cell
    if(cv)
    for(int a=-1; a<=nx; ++a)
    for(int c=-1; c<=ny; ++c)
    if(p->flagslice4[(a-p->imin)*p->jmax + c-p->jmin]>0)
    b->bed(a,c) = b->bed0(a,c) = cells.mean(id(a,c));

    SLICELOOP4
    {
    b->bed(i,j) = b->bed0(i,j) = cells.mean(id(i,j));
    emax(i,j) = -1.0e20;
    }
}

void sflow_subgrid::from_eta(lexer *p, fdm2D *b, ghostcell *pgc)
{
    SLICELOOP4
    b->WL(i,j) = volume(i,j,b->eta(i,j));

    from_WL(p,b,b->WL,b->eta);
    pgc->gcsl_start4(p,b->WL,50);
}

void sflow_subgrid::from_WL(lexer *p, fdm2D*, slice &WL, slice &eta)
{
    SLICELOOP4
    eta(i,j) = level(i,j,WL(i,j));
}

// below its lowest point a cell holds no water; the small slope keeps groups of dry cells regular (si_eta2D::solve_wetdry)
static const double sub_eps = 1.0e-8;

double sflow_subgrid::Ve(int a, int c, double e) const {return e<low(a,c) ? sub_eps*(e-low(a,c)) : volume(a,c,e);}
double sflow_subgrid::Pe(int a, int c, double e) const {return e<low(a,c) ? sub_eps : max(share(a,c,e),sub_eps);}

void sflow_subgrid::rows(lexer *p, slice &rhs, slice &bdiag, slice &eta, slice &rr, slice &re)
{
    SLICELOOP4
    {
    const double e = eta(i,j), pe = Pe(i,j,e);
    ek(i,j) = e;
    re(i,j) = pe + bdiag(i,j);
    rr(i,j) = rhs(i,j) - Ve(i,j,e) + pe*e;
    }
}

double sflow_subgrid::change(int a, int c, double eta)
{
    const double e = ek(a,c);
    return fabs(Ve(a,c,eta) - Ve(a,c,e) - Pe(a,c,e)*(eta-e));
}

int sflow_subgrid::solve(lexer *p, ghostcell *pgc, si_eta2D *psi, solver2D *psolv, slice &ax, slice &ay, slice &rhs, slice &bdiag, slice &eta, int &dry)
{
    int it = 0;

    while(it<ITMAX)
    {
        rows(p,rhs,bdiag,eta,r,react);

        psi->solve(p,pgc,psolv,ax,ay,r,eta,react);
        ++it;

        if(p->mpi_size>1 || p->periodic2==2)
        {
        pgc->gcslparax(p,eta,4);
        pgc->gcslparacox(p,eta,14);
        }

        double err = 0.0;

        SLICELOOP4
        err = max(err,change(i,j,eta(i,j)));

        if(pgc->globalmax(err)<TOL)
        break;
    }

    dry = 0;

    SLICELOOP4
    if(eta(i,j)<=low(i,j))
    ++dry;

    dry = pgc->globalisum(dry);

    return it;
}

double sflow_subgrid::edge_depth(int di, int dj, double eta) const
{
    const int dir = di!=0 ? 1 : 2, a = di<0 ? i-1 : i, c = dj<0 ? j-1 : j;
    const double sh = fshare(dir,a,c,eta);

    return sh>0.0 ? area(dir,a,c,eta)/sh : 0.0;
}

size_t sflow_subgrid::edge_id(lexer *p, int di, int dj) const
{
    const int side = di<0 ? 0 : (di>0 ? 1 : (dj<0 ? 2 : 3));
    return size_t(side)*size_t(p->imax)*size_t(p->jmax) + size_t(IJ);
}

void sflow_subgrid::set_edge(lexer *p, int di, int dj, double eta)
{
    if(edge_eta.empty())
    edge_eta.assign(4*size_t(p->imax)*size_t(p->jmax),-1.0e20);

    edge_eta[edge_id(p,di,dj)] = eta;
}

double sflow_subgrid::edge(lexer *p, int di, int dj) const
{
    return edge_eta.empty() ? -1.0e20 : edge_eta[edge_id(p,di,dj)];
}

void sflow_subgrid::maximum(lexer *p, fdm2D *b)
{
    SLICELOOP4
    if(p->wet[IJ]==1)
    emax(i,j) = max(emax(i,j),b->eta(i,j));
}

void sflow_subgrid::raster(lexer *p, fdm2D *b, const hydro_raster &ras, vector<float> &dm, vector<float> &de, const function<bool(int,int)> &own)
{
    auto put = [&](int a, int c, int ir, int jr, double z)
    {
        const size_t q = size_t(jr)*size_t(ras.nc)+size_t(ir);
        dm[q] = float(max(emax(a,c)+wd-z,0.0));

        if(p->wet[(a-p->imin)*p->jmax + c-p->jmin]==1)
        de[q] = float(max(b->eta(a,c)+wd-z,0.0));
    };

    // curvilinear grid: the points of the raster in the quadrilateral of every cell
    if(p->geo_curv==1)
    {
        SLICELOOP4
        if(own(i,j))
        {
            double X[4], Y[4], x1 = 1.0e20, x2 = -1.0e20, y1 = 1.0e20, y2 = -1.0e20, s = 0.0;
            const int o[4][2] = {{0,0},{1,0},{1,1},{0,1}};

            for(int k=0; k<4; ++k)
            {
            X[k] = p->XN2D[p->nij(i+o[k][0],j+o[k][1])];
            Y[k] = p->YN2D[p->nij(i+o[k][0],j+o[k][1])];
            p->XYout(X[k],Y[k]);
            x1 = min(x1,X[k]);
            x2 = max(x2,X[k]);
            y1 = min(y1,Y[k]);
            y2 = max(y2,Y[k]);
            }

            for(int k=0; k<4; ++k)
            s += X[k]*Y[(k+1)%4] - X[(k+1)%4]*Y[k];

            for(int jr=max(int((y1-ras.y0)/ras.dy)-1,0); jr<min(int((y2-ras.y0)/ras.dy)+2,ras.nr); ++jr)
            for(int ir=max(int((x1-ras.x0)/ras.dx)-1,0); ir<min(int((x2-ras.x0)/ras.dx)+2,ras.nc); ++ir)
            {
                const double x = ras.x0+(ir+0.5)*ras.dx, y = ras.y0+(jr+0.5)*ras.dy;
                bool in = true;
                double z;

                for(int k=0; k<4; ++k)
                in = in && ((X[(k+1)%4]-X[k])*(y-Y[k]) - (Y[(k+1)%4]-Y[k])*(x-X[k]))*(s>0.0 ? 1.0 : -1.0)>=-1.0e-9*fabs(s);

                if(in && ras.at(x,y,z))
                put(i,j,ir,jr,z);
            }
        }

        return;
    }

    auto find = [&](const double *N, int m, double x)
    {
        if(x<N[marge] || x>=N[m+marge])
        return -1;
        return int(upper_bound(N+marge,N+marge+m+1,x)-(N+marge))-1;
    };

    for(int jr=0; jr<ras.nr; ++jr)
    for(int ir=0; ir<ras.nc; ++ir)
    {
        double x = ras.x0+(ir+0.5)*ras.dx, y = ras.y0+(jr+0.5)*ras.dy, z;

        if(!ras.at(x,y,z))
        continue;

        p->XYin(x,y);
        i = find(p->XN,p->knox,x);
        j = find(p->YN,p->knoy,y);

        if(i<0 || j<0 || p->flagslice4[IJ]<=0)
        continue;

        put(i,j,ir,jr,z);
    }
}

void sflow_subgrid::finish(lexer *p, ghostcell *pgc, const vector<pair<lexer*,fdm2D*>> &grids, const function<bool(int,int,int)> &own)
{
    // the water depth on the raster: the level of the cell minus the raster value
    hydro_raster ras;
    string err;

    if(!ras.read("subgrid-topo.asc",err))
    return;

    const size_t n = size_t(ras.nc)*size_t(ras.nr);
    vector<float> dm(n,0.0f), de(n,0.0f);

    for(int k=0; k<int(grids.size()); ++k)
    grids[k].second->sg->raster(grids[k].first,grids[k].second,ras,dm,de,[&](int a, int c) {return own(k,a,c);});

    if(p->mpirank==0)
    mkdir("./REEF3D_SFLOW_Subgrid",0777);

    vector<float> all(p->mpirank==0 ? n : 1);

    for(int k=0; k<2; ++k)
    {
        for(size_t o=0; o<n; o+=size_t(1)<<30)
        MPI_Reduce((k==0 ? dm : de).data()+o,all.data()+(p->mpirank==0 ? o : 0),int(min(n-o,size_t(1)<<30)),MPI_FLOAT,MPI_MAX,0,pgc->mpi_comm);

        if(p->mpirank!=0)
        continue;

        ofstream f(k==0 ? "./REEF3D_SFLOW_Subgrid/max-depth.asc" : "./REEF3D_SFLOW_Subgrid/depth.asc");
        f<<setprecision(12)<<"ncols "<<ras.nc<<"\nnrows "<<ras.nr<<"\nxllcorner "<<ras.x0<<"\nyllcorner "<<ras.y0;

        if(ras.dx==ras.dy)
        f<<"\ncellsize "<<ras.dx;

        else
        f<<"\ndx "<<ras.dx<<"\ndy "<<ras.dy;

        f<<"\nNODATA_value -9999\n"<<setprecision(4);

        for(int jr=ras.nr-1; jr>=0; --jr)
        {
        for(int ir=0; ir<ras.nc; ++ir)
        f<<all[size_t(jr)*size_t(ras.nc)+size_t(ir)]<<(ir+1<ras.nc ? ' ' : '\n');
        }
    }
}
