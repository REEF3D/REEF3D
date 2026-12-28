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

#include"netcdf_output.h"
#include"hydro_sflow.h"
#include"sflow_transport.h"
#include"lexer.h"
#include"fdm2D.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"increment.h"
#include<cmath>
#include<iostream>

#ifndef VERSION
#define VERSION "unknown"
#endif

using namespace std;

namespace
{
    const int &marge = increment::marge;
    const double FILL = 9.969209968386869e36;       // NC_FILL_FLOAT

    int ij(const lexer *p, int i, int j) {return (i-p->imin)*p->jmax + (j-p->jmin);}
}

bool netcdf_output::on(const lexer *p)
{
    return p->P17>0.0;
}

netcdf_output::netcdf_output(lexer *p, ghostcell *pgc, const string &model) : file("./REEF3D_"+model+".nc")
{
    if(p->geo_mb>0)
    {
        if(p->mpirank==0)
        cout<<endl<<"!!! NetCDF output (P 17): not with multi-block grids !!!"<<endl<<endl;

        pgc->final(true);
        exit(1);
    }

    twoD = p->geo_curv==1 || (p->cms_flag==1 && fabs(sin(p->alpha_grid))>1.0e-12);
    ca = p->cms_flag==1 ? cos(p->alpha_grid) : 1.0;
    sa = p->cms_flag==1 ? sin(p->alpha_grid) : 0.0;
}

bool netcdf_output::pending(const lexer *p)
{
    return on(p) && p->simtime>=tnext-1.0e-9*p->P17;
}

bool netcdf_output::due(lexer *p)
{
    if(!ready)
    return true;

    return p->simtime>=tnext-1.0e-9*p->P17;
}

int netcdf_output::add(const string &name, const string &unit, const string &standard, const string &text, bool layers, value f)
{
    const vector<int> dims = layers ? vector<int>{dt,dz,dy,dx} : vector<int>{dt,dy,dx};
    const int v = nc.var(name,'f',dims);
    nc.att(v,"units",unit);

    if(!standard.empty())
    nc.att(v,"standard_name",standard);

    nc.att(v,"long_name",text);
    nc.att(v,"_FillValue",FILL,'f');

    if(twoD)
    nc.att(v,"coordinates","y x");

    fl.push_back({v,layers,f});
    return v;
}

void netcdf_output::define(lexer *p, ghostcell *pgc)
{
    // the pieces of the ranks
    const int me[4] = {p->origin_i,p->origin_j,p->knox,p->knoy};
    bx.assign(4*p->mpi_size,0);
    MPI_Gather(me,4,MPI_INT,bx.data(),4,MPI_INT,0,pgc->mpi_comm);

    nc.att(-1,"Conventions","CF-1.8");
    nc.att(-1,"title",string("REEF3D::")+(p->A10==2 ? "SFLOW" : "NHFLOW"));
    nc.att(-1,"source",string("REEF3D ")+VERSION);

    dt = nc.dim("time",0);
    if(p->A10==5)
    dz = nc.dim("layer",p->knoz);
    dy = nc.dim(twoD ? "j" : "y",p->gknoy);
    dx = nc.dim(twoD ? "i" : "x",p->gknox);

    vt = nc.var("time",'d',{dt});
    nc.att(vt,"units","seconds since 2000-01-01 00:00:00");
    nc.att(vt,"standard_name","time");
    nc.att(vt,"axis","T");
    nc.att(vt,"calendar","standard");

    if(p->A10==5)
    {
    vz = nc.var("layer",'f',{dz});
    nc.att(vz,"units","1");
    nc.att(vz,"long_name","height above the bed over the water depth, layer centre");
    nc.att(vz,"axis","Z");
    nc.att(vz,"positive","up");
    }

    vy = nc.var("y",'d',twoD ? vector<int>{dy,dx} : vector<int>{dy});
    vx = nc.var("x",'d',twoD ? vector<int>{dy,dx} : vector<int>{dx});

    for(int v : {vx,vy})
    {
    nc.att(v,"units","m");
    nc.att(v,"standard_name",v==vx ? "projection_x_coordinate" : "projection_y_coordinate");
    if(!twoD)
    nc.att(v,"axis",v==vx ? "X" : "Y");
    }

    vb = nc.var("bed_level",'f',{dy,dx});
    nc.att(vb,"units","m");
    nc.att(vb,"long_name","bed level at the start");
    nc.att(vb,"_FillValue",FILL,'f');
    if(twoD)
    nc.att(vb,"coordinates","y x");
}

void netcdf_output::gather(lexer *p, ghostcell *pgc, const value &f, int nk)
{
    const int n = p->knox*p->knoy*nk;
    vector<float> mine(n);
    size_t m = 0;

    for(int k=0; k<nk; ++k)
    for(int j=0; j<p->knoy; ++j)
    for(int i=0; i<p->knox; ++i)
    mine[m++] = float(p->flagslice4[ij(p,i,j)]>0 ? f(i,j,k) : FILL);

    vector<int> num(p->mpi_size,0), off(p->mpi_size,0);
    vector<float> got;

    if(p->mpirank==0)
    {
        int s = 0;

        for(int r=0; r<p->mpi_size; ++r)
        {
        num[r] = bx[4*r+2]*bx[4*r+3]*nk;
        off[r] = s;
        s += num[r];
        }

        got.resize(s);
        all.assign(size_t(p->gknox)*p->gknoy*nk,float(FILL));
    }

    MPI_Gatherv(mine.data(),n,MPI_FLOAT,got.data(),num.data(),off.data(),MPI_FLOAT,0,pgc->mpi_comm);

    if(p->mpirank==0)
    for(int r=0; r<p->mpi_size; ++r)
    {
        size_t q = off[r];

        for(int k=0; k<nk; ++k)
        for(int j=0; j<bx[4*r+3]; ++j)
        for(int i=0; i<bx[4*r+2]; ++i)
        all[(size_t(k)*p->gknoy + bx[4*r+1]+j)*p->gknox + bx[4*r]+i] = got[q++];
    }
}

void netcdf_output::open(lexer *p, ghostcell *pgc, const value &bed)
{
    int cont = 0;

    if(p->mpirank==0)
    {
        cont = (p->I45>0 && nc.reopen(file)) ? 1 : 0;

        if(cont==1)
        {
            // the records before the time of the restart stay
            while(rec<nc.records() && nc.get(vt,rec)<p->simtime-1.0e-6*p->P17)
            ++rec;
        }

        else if(!nc.create(file))
        cout<<"!!! NetCDF output (P 17): "<<file<<" can not be written !!!"<<endl;
    }

    pgc->bcast_int(&cont,1);

    // coordinates and bed
    auto xy = [&](int i, int j, int c)
    {
        double x = p->geo_curv==1 ? p->XC2D[ij(p,i,j)] : p->XP[i+marge], y = p->geo_curv==1 ? p->YC2D[ij(p,i,j)] : p->YP[j+marge];
        p->XYout(x,y);
        return c==0 ? x : y;
    };

    vector<double> X(p->mpirank==0 ? size_t(p->gknox)*p->gknoy : 1), got(X.size());
    vector<int> num(p->mpi_size,0), off(p->mpi_size,0);

    if(p->mpirank==0)
    for(int r=0, s=0; r<p->mpi_size; ++r)
    {
    num[r] = bx[4*r+2]*bx[4*r+3];
    off[r] = s;
    s += num[r];
    }

    for(int c=0; c<2; ++c)
    {
        vector<double> mine;

        for(int j=0; j<p->knoy; ++j)
        for(int i=0; i<p->knox; ++i)
        mine.push_back(xy(i,j,c));

        MPI_Gatherv(mine.data(),int(mine.size()),MPI_DOUBLE,got.data(),num.data(),off.data(),MPI_DOUBLE,0,pgc->mpi_comm);

        if(p->mpirank==0)
        for(int r=0; r<p->mpi_size; ++r)
        {
            size_t q = off[r];

            for(int j=0; j<bx[4*r+3]; ++j)
            for(int i=0; i<bx[4*r+2]; ++i)
            X[size_t(bx[4*r+1]+j)*p->gknox + bx[4*r]+i] = got[q++];
        }

        if(p->mpirank==0 && cont==0)
        {
            if(twoD)
            nc.put(c==0 ? vx : vy,-1,X.data(),X.size());

            else
            {
                vector<double> a(c==0 ? p->gknox : p->gknoy);
                for(size_t n=0; n<a.size(); ++n)
                a[n] = c==0 ? X[n] : X[n*p->gknox];
                nc.put(c==0 ? vx : vy,-1,a.data(),a.size());
            }
        }
    }

    if(vz>=0 && p->mpirank==0 && cont==0)
    {
        vector<double> s(p->knoz);
        for(int k=0; k<p->knoz; ++k)
        s[k] = 0.5*(p->ZN[k+marge] + p->ZN[k+1+marge]);
        nc.put(vz,-1,s.data(),s.size());
    }

    gather(p,pgc,bed,1);

    if(p->mpirank==0 && cont==0)
    nc.put(vb,-1,all.data(),all.size());

    ready = true;

    // a run that goes on: the next output is that of the run before
    if(cont==1)
    {
        if(p->mpirank==0 && rec>0)
        tnext = p->P17*(floor(nc.get(vt,rec-1)/p->P17+1.0e-9)+1.0);

        pgc->bcast_double(&tnext,1);
    }
}

void netcdf_output::write(lexer *p, ghostcell *pgc)
{
    for(const field &f : fl)
    {
        gather(p,pgc,f.f,f.layers ? p->knoz : 1);

        if(p->mpirank==0)
        nc.put(f.id,rec,all.data(),all.size());
    }

    if(p->mpirank==0)
    {
        const double t = p->simtime;
        nc.put(vt,rec,&t,1);
        nc.end_record(rec);
    }

    ++rec;

    tnext = p->P17*(floor(p->simtime/p->P17+1.0e-9)+1.0);
}

void netcdf_output::start(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!due(p))
    return;

    if(!ready)
    {
        auto wet = [p,b](int i, int j) {return p->wet[ij(p,i,j)]==1 && b->WL(i,j)>p->A244;};
        define(p,pgc);

        add("water_level","m","sea_surface_height_above_geoid","water level",false,[=](int i, int j, int) {return wet(i,j) ? b->eta(i,j)+p->wd : FILL;});
        add("water_depth","m","sea_floor_depth_below_sea_surface","water depth, mean of the cell",false,[=](int i, int j, int) {return b->WL(i,j);});
        add("u","m/s","","depth mean velocity along x",false,[=,this](int i, int j, int) {return wet(i,j) ? ca*b->U(i,j)-sa*b->V(i,j) : FILL;});
        add("v","m/s","","depth mean velocity along y",false,[=,this](int i, int j, int) {return wet(i,j) ? sa*b->U(i,j)+ca*b->V(i,j) : FILL;});

        if(p->A260>0)
        add("eddy_viscosity","m2/s","","eddy viscosity",false,[=](int i, int j, int) {return wet(i,j) ? b->eddyv(i,j) : FILL;});

        if(b->hydro!=nullptr && p->R10>0)
        add("rain","mm/h","","rain",false,[=](int i, int j, int) {return 3.6e6*b->hydro->R(i,j);});

        if(b->trans!=nullptr)
        b->trans->fields([&](const string &name, const string &unit, slice4 &f)
        {
            slice4 *q = &f;
            const bool bed = name.compare(0,8,"mud_bed_")==0;
            add(name,unit,"",name,false,[=](int i, int j, int) {return bed || wet(i,j) ? (*q)(i,j) : FILL;});
        });

        open(p,pgc,[=](int i, int j, int) {return b->bed(i,j);});

        if(!due(p))
        return;
    }

    write(p,pgc);
}

void netcdf_output::start(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!due(p))
    return;

    if(!ready)
    {
        auto wet = [p](int i, int j) {return p->wet[ij(p,i,j)]==1;};
        auto id = [p](int i, int j, int k) {return (i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + k-p->kmin;};
        define(p,pgc);

        auto mean = [=](const double *a, int i, int j)
        {
            double s = 0.0;
            for(int k=0; k<p->knoz; ++k)
            s += a[id(i,j,k)]*p->DZN[k+marge];
            return s;
        };

        add("water_level","m","sea_surface_height_above_geoid","water level",false,[=](int i, int j, int) {return wet(i,j) ? d->eta(i,j)+p->wd : FILL;});
        add("water_depth","m","sea_floor_depth_below_sea_surface","water depth",false,[=](int i, int j, int) {return d->WL(i,j);});
        add("u_mean","m/s","","depth mean velocity along x",false,[=,this](int i, int j, int) {return wet(i,j) ? ca*mean(d->U,i,j)-sa*mean(d->V,i,j) : FILL;});
        add("v_mean","m/s","","depth mean velocity along y",false,[=,this](int i, int j, int) {return wet(i,j) ? sa*mean(d->U,i,j)+ca*mean(d->V,i,j) : FILL;});
        add("u","m/s","","velocity along x",true,[=,this](int i, int j, int k) {return wet(i,j) ? ca*d->U[id(i,j,k)]-sa*d->V[id(i,j,k)] : FILL;});
        add("v","m/s","","velocity along y",true,[=,this](int i, int j, int k) {return wet(i,j) ? sa*d->U[id(i,j,k)]+ca*d->V[id(i,j,k)] : FILL;});
        add("w","m/s","upward_sea_water_velocity","vertical velocity",true,[=](int i, int j, int k) {return wet(i,j) ? d->W[id(i,j,k)] : FILL;});

        if(d->SALT!=nullptr)
        add("salinity","1e-3","sea_water_salinity","salinity",true,[=](int i, int j, int k) {return wet(i,j) ? d->SALT[id(i,j,k)] : FILL;});

        if(d->TEMP!=nullptr)
        add("temperature","degree_Celsius","sea_water_temperature","temperature",true,[=](int i, int j, int k) {return wet(i,j) ? d->TEMP[id(i,j,k)] : FILL;});

        open(p,pgc,[=](int i, int j, int) {return d->bed(i,j);});

        if(!due(p))
        return;
    }

    write(p,pgc);
}
