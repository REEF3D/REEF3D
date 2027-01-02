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

// REEF3D::HYDRO with SFLOW on a device (N 60, sflow_device_hydro.cpp): the inputs of the step to the device, the volumes of the
// budget from it. The device has the sources, the losses and the cumulative infiltration; the host forms the rates, reads the
// sums of the cells when the budget is due (or the exchange with the catchment model) and adds the rain up.

#include"hydro_sflow.h"
#include"hydro_sflow_sewer.h"
#include"sflow_device.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include<array>
#include<cmath>
#include<vector>

void hydro_sflow::device_start(lexer *p, fdm2D*, sflow_device *dev)
{
    // the sums of the device at the start (a restart has the losses of the run before in them)
    dev->hydro_sum(0.0,dlast);
    darea = 0.0;

    SLICELOOP4
    darea += p->cellarea(i,j);
}

// the rates of the step (inputs_step, grid_prepare) at p->simtime, held over p->dt
void hydro_sflow::device_prepare(lexer *p, fdm2D*, ghostcell *pgc, sflow_device *dev)
{
    inputs_step(p,pgc);
    qsrc += qcpl;

    const double uni = (p->R10==1 || p->R10==2) ? rw : 0.0;

    // the field of the cells: rasters of the rain, runoff of the catchment model
    if(!dset || dcnew || (p->R10==3 && (rk!=drk || rlin!=drlin || (rlin && rw!=drw))))
    {
        device_rain(p);

        if(p->R10==3)
        SLICELOOP4
        {
        const double xw = p->Xout(xc(p,i,j),yc(p,i,j)), yw = p->Yout(xc(p,i,j),yc(p,i,j));
        R(i,j) = rlin ? (1.0-rw)*rate(ra,xw,yw) + rw*rate(rb,xw,yw) : rate(ra,xw,yw);
        }

        else
        SLICELOOP4
        R(i,j) = 0.0;

        SLICELOOP4
        S(i,j) = R(i,j) + (cpl ? C(i,j) : 0.0);

        dqras = 0.0;
        if(p->R10==3)
        dqras = grid_rain(p,[](int,int){return true;});

        dev->hydro_field(S.V,R.V);
        dset = true;
        dcnew = false;
        drk = rk;
        drlin = rlin;
        drw = rw;
    }

    dev->hydro_uniform(uni);
    drun = uni;
    qrain = uni*darea + dqras;

    // the point sources: the sources and abstractions of a cell together
    for(const cell &c : cells)
    {
        double s = S(c.ci,c.cj), a = 0.0;

        for(const cell &e : cells)
        if(e.ci==c.ci && e.cj==c.cj)
        {
        const double q = src[e.n].q;
        s += q>0.0 ? q/e.area : 0.0;
        a += q<0.0 ? -q/e.area : 0.0;
        }

        dev->hydro_point(c.ci,c.cj,s,a);
    }

    // the cumulative rain of the cells
    dru += uni*p->dt;
    drt += p->dt;
    ddt = p->dt;
}

// the cumulative rain of the cells until now
void hydro_sflow::device_rain(lexer *p)
{
    if(dru==0.0 && drt==0.0)
    return;

    if(p->R10>0)
    SLICELOOP4
    Rc(i,j) += dru + (p->R10==3 ? R(i,j)*drt : 0.0);

    dru = drt = 0.0;
}

void hydro_sflow_sewer::device_step(lexer *p, fdm2D *b, ghostcell *pgc, sflow_device *dev, double &up, double &down)
{
    slice &L = b->hydro->L;
    vector<array<double,4>> v(cells.size()), d;

    for(size_t q=0; q<cells.size(); ++q)
    {
        const int a = cells[q].i, c = cells[q].j;

        dev->hydro_get(a,c,v[q].data());
        b->WL(a,c) = v[q][0];
        b->UH(a,c) = b->VH(a,c) = b->WH(a,c) = 1.0;
        L(a,c) = 0.0;
    }

    step(p,b,pgc,up,down);

    for(size_t q=0; q<cells.size(); ++q)
    {
        const int a = cells[q].i, c = cells[q].j;
        const double f = b->UH(a,c);

        if(L(a,c)!=0.0)
        d.push_back({double(a),double(c),-L(a,c),f});

        // the momentum of the host: of the cell after the exchange
        b->UH(a,c) = f*v[q][1];
        b->VH(a,c) = f*v[q][2];
        b->WH(a,c) = f*v[q][3];
    }

    dev->hydro_add(d);
}

// the pipe network (R 120), after the losses of the step: on the host, with the cells it has in the grid
void hydro_sflow::device_exchange(lexer *p, fdm2D *b, ghostcell *pgc, sflow_device *dev)
{
    double up = 0.0, down = 0.0;

    sewer->device_step(p,b,pgc,dev,up,down);

    Vsrc += up;
    Vabs += down;
}

// after the step: the volumes the host knows
void hydro_sflow::device_step(lexer *p)
{
    Vrain += ddt*qrain;
    Vsrc += ddt*qsrc;
    Vcpl += ddt*qcpl;
    Vqi += ddt*(bq_set ? bq_in : p->Qi);
    Vqo += ddt*(bq_set ? bq_out : p->Qo);
    bq_set = false;
}

// the losses and the storage from the cells of the device
void hydro_sflow::device_volumes(lexer *p, sflow_device *dev)
{
    double v[5];
    dev->hydro_sum(wetting(p) ? -1.0 : p->A244*(1.0+1.0e-9),v);

    Vstore = v[0];
    Vevap += v[1] - dlast[1];
    Vinf += v[2] - dlast[2];
    Vabs += v[3] - dlast[3];

    for(int k=0; k<5; ++k)
    dlast[k] = v[k];
}

// the fields and volumes of the host at the end of a step: outputs, checkpoints, the exchange with the catchment model
void hydro_sflow::device_fields(lexer *p, sflow_device *dev)
{
    device_rain(p);
    device_volumes(p,dev);
    dev->hydro_pull(F.V);

    // (the uniform rain: the rate for the output)
    if(p->R10==1 || p->R10==2)
    SLICELOOP4
    R(i,j) = drun;
}

void hydro_sflow::device_budget(lexer *p, fdm2D *b, ghostcell *pgc, sflow_device *dev)
{
    if(!budget_due(p) && !(p->count%p->P12==0))
    return;

    device_volumes(p,dev);
    budget(p,b,pgc,int(dlast[4]+0.5));
}

// explicit scheme: the step in which a source fills its cell (timestep)
void hydro_sflow::device_timestep(lexer *p, fdm2D *b, ghostcell *pgc, sflow_device *dev)
{
    if(p->A226==1 || p->N48==0 || src.empty())
    return;

    for(const cell &c : cells)
    b->WL(c.ci,c.cj) = dev->hydro_depth(c.ci,c.cj);

    timestep(p,b,pgc);
}
