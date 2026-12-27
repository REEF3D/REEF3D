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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"ghostcell.h"
#include"lexer.h"
#include"time.h"

double ghostcell::globalsum(double sendsum)
{
    if(local_red)
    return sendsum;
    MPI_Allreduce(&sendsum,&recvsum,1,MPI_DOUBLE,MPI_SUM,mpi_comm);
    return recvsum;
}

void ghostcell::globalsum(double *vals, int num)
{
    if(local_red)
    return;
    if(num>0)
    MPI_Allreduce(MPI_IN_PLACE,vals,num,MPI_DOUBLE,MPI_SUM,mpi_comm);
}

// 64-bit sum of counts that can exceed INT_MAX on large grids (cells, columns)
long long ghostcell::globallsum(long long sendlsum)
{
    if(local_red)
    return sendlsum;
    long long recvlsum=0;
    MPI_Allreduce(&sendlsum,&recvlsum,1,MPI_LONG_LONG,MPI_SUM,mpi_comm);
    return recvlsum;
}

// in-place elementwise sum over all ranks of mpi_comm (also with local reductions on) of arrays longer than
// INT_MAX values: in chunks of 2^30 (the MPI count is int)
void ghostcell::globalsum_n(double *vals, size_t num)
{
    const size_t chunk = size_t(1)<<30;
    for(size_t off=0; off<num; off+=chunk)
    MPI_Allreduce(MPI_IN_PLACE,vals+off,int(num-off<chunk ? num-off : chunk),MPI_DOUBLE,MPI_SUM,mpi_comm);
}

int ghostcell::globalisum(int sendisum)
{
    if(local_red)
    return sendisum;
    MPI_Allreduce(&sendisum,&recvisum,1,MPI_INT,MPI_SUM,mpi_comm);
    return recvisum;
}

double ghostcell::globalmin(double sendmin)
{
    if(local_red)
    return sendmin;
    MPI_Allreduce(&sendmin,&recvmin,1,MPI_DOUBLE,MPI_MIN,mpi_comm);
    return recvmin;
}

void ghostcell::globalmax(double *vals, int num)
{
    if(local_red)
    return;
    if(num>0)
    MPI_Allreduce(MPI_IN_PLACE,vals,num,MPI_DOUBLE,MPI_MAX,mpi_comm);
}

double ghostcell::globalmax(double sendmax)
{
    if(local_red)
    return sendmax;
    MPI_Allreduce(&sendmax,&recvmax,1,MPI_DOUBLE,MPI_MAX,mpi_comm);
    return recvmax;
}

int ghostcell::globalimin(int sendimin)
{
    if(local_red)
    return sendimin;
    MPI_Allreduce(&sendimin,&recvimin,1,MPI_INT,MPI_MIN,mpi_comm);
    return recvimin;
}

int ghostcell::globalimax(int sendimax)
{
    if(local_red)
    return sendimax;
    MPI_Allreduce(&sendimax,&recvimax,1,MPI_INT,MPI_MAX,mpi_comm);
    return recvimax;
}

double ghostcell::timesync(double t)
{
    MPI_Bcast(&t,1,MPI_DOUBLE,0,mpi_comm);
    return t;
}

void ghostcell::globalctrl(lexer* p)
{
    MPI_Bcast(p->ictrl,p->ctrlsize,MPI_INT,0,mpi_comm);
    MPI_Bcast(p->dctrl,p->ctrlsize,MPI_DOUBLE,0,mpi_comm);
}

double ghostcell::timer()
{
    double t=0.0;
    t=MPI_Wtime();
    return t;
}


