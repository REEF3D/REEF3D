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
Authors: Hans Bihs, Alexander Hanke
--------------------------------------------------------------------*/

#include"ghostcell.h"
#include"lexer.h"

void ghostcell::gcx_cart_topology(lexer* p)
{
    // one rank that is its own periodic neighbour (FNPF, NHFLOW, SFLOW, read_grid): the exchanges are on
    if(p->mpi_size==1 && (p->periodic1==2 || p->periodic2==2))
    do_comms = true;

    // Topology Setup
    if (p->mz>1) // 3D
    {
        ndims = 3;
    }
    else if (p->my>1 || p->periodic2==2) // 2D (also one rank in y that is its own periodic neighbour)
    {
        ndims = 2;
    }
    else // 1D
    {
        ndims = 1;
    }

    if (cart_comm != MPI_COMM_NULL)
    {
        MPI_Comm_free(&cart_comm);
    }

    int dims[3] = {p->mx, p->my, p->mz};
    MPI_Dims_create(p->mpi_size, ndims, dims);

    int periods[3] = {p->periodic1,p->periodic2,p->periodic3};
    MPI_Cart_create(mpi_comm, ndims, dims, periods, false, &cart_comm);

    int cart_neg = MPI_PROC_NULL;
    int cart_pos = MPI_PROC_NULL;

    if (p->mx>1 || p->periodic1==2)
    {
        MPI_Cart_shift(cart_comm, 0, 1, &cart_neg, &cart_pos);
        neighbors[0] = cart_neg;
        neighbors[1] = cart_pos;
    }

    if (p->my>1 || p->periodic2==2)
    {
        MPI_Cart_shift(cart_comm, 1, 1, &cart_neg, &cart_pos);
        neighbors[2] = cart_neg;
        neighbors[3] = cart_pos;
    }

    if (p->mz>1)
    {
        MPI_Cart_shift(cart_comm, 2, 1, &cart_neg, &cart_pos);
        neighbors[4] = cart_neg;
        neighbors[5] = cart_pos;
    }

    // Topology Test
    bool error = false;
    const int nb[6] = {p->nb1, p->nb4, p->nb3, p->nb2, p->nb5, p->nb6};

    for (int dir = 0; dir < 6; ++dir)
    {
        const int expected = (nb[dir] == -2) ? MPI_PROC_NULL : nb[dir];
        if (neighbors[dir] != expected) {
            error = true;
            std::cerr << "Rank " << p->mpirank << " mismatch dir " << dir
                      << " cart=" << neighbors[dir] << " nb=" << expected << std::endl;
        }
    }
    if(cart_comm == MPI_COMM_NULL)
        error = true;

    if(error)
    {
        std::cerr << "MPI Cartesian topology does not match user-specified neighbours or doesn't exist. Exiting." << std::endl;
        exit(1);
    }
}
