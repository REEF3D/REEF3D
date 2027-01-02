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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"ghostcell.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_fnpf.h"
#include"fdm_nhf.h"
#include<sstream>
#include"reef3d_mpmd.h"

ghostcell::ghostcell(int& argc, char **argv, lexer *p) : margin(p->margin)
{
    MPI_Init(&argc,&argv);
    
    // several models in one job (MPMD, reefcouple): this model's communicator
    reef3d_mpmd::split(argc,argv);
    MPI_Comm_dup(reef3d_comm(),&mpi_comm);

    MPI_Comm_rank(mpi_comm,&p->mpirank);
    MPI_Comm_size(mpi_comm,&p->mpi_size);

    ghostcell::p=p;

    if(p->mpi_size==1)
    do_comms = false;
}


ghostcell::ghostcell(lexer *p) : margin(p->margin)
{
    MPI_Comm_dup(reef3d_comm(),&mpi_comm);

    MPI_Comm_rank(mpi_comm,&p->mpirank);
    MPI_Comm_size(mpi_comm,&p->mpi_size);

    ghostcell::p=p;

    if(p->mpi_size==1)
    do_comms = false;
}

void ghostcell::gc_ini(lexer* p)
{
    paramargin=margin;
    gamma=p->B29;

    if(p->B23==1)
        orderdir=2;
    else if(p->B23==2)
        orderdir=3;

    if(p->B20==1)
    {
        gclabel_u=4;
        gclabel_v=4;
        gclabel_w=4;

        gclabel_utopo=4;
        gclabel_vtopo=4;
        gclabel_wtopo=4;
    }
    else if(p->B20==2)
    {
        gclabel_u=5;
        gclabel_v=5;
        gclabel_w=5;

        gclabel_utopo=5;
        gclabel_vtopo=5;
        gclabel_wtopo=5;
    }
    else if(p->B20==3)
    {
        gclabel_u=2;
        gclabel_v=2;
        gclabel_w=2;

        gclabel_utopo=2;
        gclabel_vtopo=2;
        gclabel_wtopo=2;
    }
    else if(p->B20==4)
    {
        gclabel_u=5;
        gclabel_v=5;
        gclabel_w=5;

        gclabel_utopo=4;
        gclabel_vtopo=4;
        gclabel_wtopo=4;
    }

    gclabel_k=4;
    gclabel_e=4;

    gclabel_u_orth=1;
    gclabel_v_orth=1;
    gclabel_w_orth=1;
    gclabel_vel=5;    

    // for reflective BC
    if(p->B23==2)
    {
        gclabel_u=12;
        gclabel_v=12;
        gclabel_w=12;

        gclabel_u_orth=11;
        gclabel_v_orth=11;
        gclabel_w_orth=11;
    }

    gclabel_lsm=4;

    awa_lable=0;
    if(p->B99>=3)
        awa_lable=1;


    if(p->B75==1)
    {
        gclabel_u_out=4;
        gclabel_v_out=4;
        gclabel_w_out=4;
    }
    else if(p->B75==2)
    {
        gclabel_u_out=6;
        gclabel_v_out=6;
        gclabel_w_out=6;
    }
    else if(p->B75==3)
    {
        gclabel_u_out=0;
        gclabel_v_out=6;
        gclabel_w_out=6;
    }

    gclabel_outflow=1;
    if(p->B60==3||p->B60==4)
        gclabel_outflow=0;

    gclabel_u_in=1;
    gclabel_v_in=1;
    gclabel_w_in=1;
    gclabel_lsm_in=gclabel_lsm;

    if(p->I230>0 || p->B98>=3 || p->B60>0)
    {
        gclabel_u_in=0;
        gclabel_v_in=0;
        gclabel_w_in=0;
        gclabel_lsm_in=0;
    }

    if(p->B98>=3)
    {
        gclabel_u_in=0;
        gclabel_v_in=0;
        gclabel_w_in=0;
        gclabel_lsm_in=0;
    }

    // B 100 1|2: relaxation wave generation (B 98 2) with the wave flux through the inlet face
    // (iowave::relax_inlet_flux sets the face, no wall there)
    if(p->B98==2 && (p->B100==1 || p->B100==2) && p->A10==6 && p->W10<=0.0)
        gclabel_u_in=0;

    // B 100 2 closes the air part of the inlet face: the water flux of the wave enters the domain net,
    // so another boundary has to let the displaced air out, e.g. an open top (patch outlet, B 441 + B 412)
    if(p->B98==2 && p->B100==2 && p->A10==6 && p->W10<=0.0 && p->B412==0 && p->mpirank==0)
        cout<<"!!! B 100 2: no pressure outlet patch (B 412). The net inflow of the wave needs a boundary to leave through, e.g. an open top (B 441 + B 412) !!!"<<endl;

    // pressure bc labels
    gclabel_press=4;
    gclabel_press_in=gclabel_press;

    if(p->B76==2 || p->B76==3)
        gclabel_press_in=0;

    // pressure inflow
    pressin_lable=0;
    if(p->B76!=1)
        pressin_lable=1;

    // pressure outflow
    pressout_lable=0;
    if(p->B77==1 || p->B77==3 || p->B77==4 || p->B77==5 || p->B77==10)
        pressout_lable=1;


    // sflow slip/no-slip
    if(p->A217==1 && p->A10==2)
    {
        gclabel_u=4;
        gclabel_v=4;
    }
    else if(p->A217==2 && p->A10==2)
    {
        gclabel_u=5;
        gclabel_v=5;
    }

    for(m=0;m<15;m++)
    {
        y[m]=0.0;
        x[m]=0.0;
    }
}

void ghostcell::fdm2D_update(fdm2D *bb)
{
    b=bb;
}

void ghostcell::fdm_fnpf_update(fdm_fnpf *cc)
{
    c=cc;
}

void ghostcell::fdm_nhf_update(fdm_nhf *dd)
{
    d=dd;
}

void ghostcell::fdm_update(fdm *aa)
{
    a=aa;
}

