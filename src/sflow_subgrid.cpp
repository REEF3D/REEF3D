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

    if(p->G1>0 || p->geo_mb>0 || p->geo_curv==1)
    stop(p,pgc,"not with mesh refinement, multi-block and curvilinear grids");

    if(p->S10>0 || p->N60>0 || p->j_dir==0 || p->W120>0 || p->W150>0)
    stop(p,pgc,"not with sediment (S 10), the device (N 60), the rheology core, slides and one cell in y");

    if(p->B90>0 || p->A750>0 || p->X10>0 || p->A380>0)
    stop(p,pgc,"not with waves (B 90, A 750), floating bodies and ice");

    hydro_raster ras;
    string err;

    if(!ras.read("subgrid-topo.asc",err))
    stop(p,pgc,err);

    long long miss = 0, all = 0;

    // the level of a point of the raster
    auto at = [&](double x, double y, double &z)
    {
        p->XYout(x,y);
        return ras.at(x,y,z);
    };

    auto count = [](double len, double d) {return min(max(int(ceil(len/d-1.0e-6)),1),200);};

    vector<double> s;

    for(int a=-1; a<=nx; ++a)
    for(int c=-1; c<=ny; ++c)
    {
        const double x0 = p->XN[a+marge], y0 = p->YN[c+marge], dx = p->DXN[a+marge], dy = p->DYN[c+marge];
        const int ma = count(dx,ras.dx), mc = count(dy,ras.dy);
        s.clear();

        for(int u=0; u<ma; ++u)
        for(int v=0; v<mc; ++v)
        {
            double z;
            const int in = (a>=0 && a<nx && c>=0 && c<ny) ? 1 : 0;
            all += in;

            if(!at(x0+(u+0.5)*dx/ma,y0+(v+0.5)*dy/mc,z))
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
        const int m = count(len,dir==1 ? ras.dy : ras.dx);
        s.clear();

        for(int u=0; u<m; ++u)
        {
            const double t = (u+0.5)*len/m;
            const double x = dir==1 ? p->XN[a+1+marge] : p->XN[a+marge]+t;
            const double y = dir==1 ? p->YN[c+marge]+t : p->YN[c+1+marge];
            const double hx = dir==1 ? 0.5*ras.dx : 0.0, hy = dir==2 ? 0.5*ras.dy : 0.0;
            double z1, z2;
            const bool o1 = at(x-hx,y-hy,z1), o2 = at(x+hx,y+hy,z2);
            const double zg = max(b->bed(a,c),b->bed(dir==1 ? a+1 : a,dir==2 ? c+1 : c));
            s.push_back(o1 && o2 ? max(z1,z2) : (o1 ? z1 : (o2 ? z2 : zg)));
        }

        (dir==1 ? fx : fy).add(s);
    }

    // the bed of the grid: the mean of the cell
    SLICELOOP4
    {
    b->bed(i,j) = b->bed0(i,j) = cells.mean(id(i,j));
    emax(i,j) = -1.0e20;
    }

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

int sflow_subgrid::solve(lexer *p, ghostcell *pgc, si_eta2D *psi, solver2D *psolv, slice &ax, slice &ay, slice &rhs, slice &bdiag, slice &eta, int &dry)
{
    // below its lowest point a cell holds no water; the small slope keeps groups of dry cells regular (si_eta2D::solve_wetdry)
    const double eps = 1.0e-8;
    int it = 0;

    auto V = [&](int a, int c, double e) {return e<low(a,c) ? eps*(e-low(a,c)) : volume(a,c,e);};
    auto P = [&](int a, int c, double e) {return e<low(a,c) ? eps : max(share(a,c,e),eps);};

    while(it<30)
    {
        SLICELOOP4
        {
        const double e = eta(i,j), pe = P(i,j,e);
        ek(i,j) = e;
        react(i,j) = pe + bdiag(i,j);
        r(i,j) = rhs(i,j) - V(i,j,e) + pe*e;
        }

        psi->solve(p,pgc,psolv,ax,ay,r,eta,react);
        ++it;

        if(p->mpi_size>1)
        {
        pgc->gcslparax(p,eta,4);
        pgc->gcslparacox(p,eta,14);
        }

        double err = 0.0;

        SLICELOOP4
        {
        const double e = ek(i,j);
        err = max(err,fabs(V(i,j,eta(i,j)) - V(i,j,e) - P(i,j,e)*(eta(i,j)-e)));
        }

        if(pgc->globalmax(err)<1.0e-6)
        break;
    }

    dry = 0;

    SLICELOOP4
    if(eta(i,j)<=low(i,j))
    ++dry;

    dry = pgc->globalisum(dry);

    return it;
}

void sflow_subgrid::maximum(lexer *p, fdm2D *b)
{
    SLICELOOP4
    if(p->wet[IJ]==1)
    emax(i,j) = max(emax(i,j),b->eta(i,j));
}

void sflow_subgrid::finish(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the water depth on the raster: the level of the cell minus the raster value
    hydro_raster ras;
    string err;

    if(!ras.read("subgrid-topo.asc",err))
    return;

    const size_t n = size_t(ras.nc)*size_t(ras.nr);
    vector<float> dm(n,0.0f), de(n,0.0f);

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

        const size_t q = size_t(jr)*size_t(ras.nc)+size_t(ir);
        dm[q] = float(max(emax(i,j)+wd-z,0.0));

        if(p->wet[IJ]==1)
        de[q] = float(max(b->eta(i,j)+wd-z,0.0));
    }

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
