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

#include "fdm.h"
#include "fsf_vtp.h"
#include "ghostcell.h"
#include "lexer.h"

void fsf_vtp::triangulation(lexer *p, fdm *a, ghostcell *pgc, field &f)
{
    int negcount, poscount;

    TPLOOP
    eta(i, j, k) = (p->ipol4phi(a, f));

    NDBASELOOP
    vertice(i, j, k) = -1;

    NDBASELOOP
    nodeflag(i, j, k) = 0;

    BASELOOP
    {
        epsi = interfac * (1.0 / 3.0) * (p->DXN[IP] + p->DYN[JP] + p->DZN[KP]);

        if(vertice(i, j, k) < 0 && fabs(a->phi(i, j, k)) < epsi)
        {
            check = 1;

            if(eta(i, j, k) < zero && eta(i - 1, j, k) < zero && eta(i - 1, j - 1, k) < zero && eta(i, j - 1, k) < zero &&
               eta(i, j, k - 1) < zero && eta(i - 1, j, k - 1) < zero && eta(i - 1, j - 1, k - 1) < zero && eta(i, j - 1, k - 1) < zero)
                check = 0;

            if(eta(i, j, k) > zero && eta(i - 1, j, k) > zero && eta(i - 1, j - 1, k) > zero && eta(i, j - 1, k) > zero &&
               eta(i, j, k - 1) > zero && eta(i - 1, j, k - 1) > zero && eta(i - 1, j - 1, k - 1) > zero && eta(i, j - 1, k - 1) > zero)
                check = 0;

            if(check == 1)
            {
                nodeflag(i, j, k) = 1;
                nodeflag(i - 1, j, k) = 1;
                nodeflag(i - 1, j - 1, k) = 1;
                nodeflag(i, j - 1, k) = 1;
                nodeflag(i, j, k - 1) = 1;
                nodeflag(i - 1, j, k - 1) = 1;
                nodeflag(i - 1, j - 1, k - 1) = 1;
                nodeflag(i, j - 1, k - 1) = 1;
            }
        }
    }

    //------
    countM = 0;
    NDBASELOOP
    if(nodeflag(i, j, k) == 1)
        ++countM;

    numtri = 6 * (countM);
    numvert = countM;

    numtri_mem = numtri;
    numvert_mem = numvert;

    p->Iarray(tri, numtri, 4);
    p->Darray(pt, numvert, 3);
    p->Darray(ls, numvert);
    p->Iarray(facet, numtri, 4);
    p->Iarray(confac, numtri);
    p->Iarray(numfac, numtri);
    p->Iarray(numpt, numtri);
    p->Darray(ccpt, numtri * 4, 3);

    countM = 0;
    NDBASELOOP
    if(nodeflag(i, j, k) == 1)
    {
        pt[countM][0] = p->posnode_x();
        pt[countM][1] = p->posnode_y();
        pt[countM][2] = p->posnode_z();

        ls[countM] = eta(i, j, k);

        vertice(i, j, k) = countM;

        ++countM;
    }

    // p. 725, 956
    count = 0;
    BASELOOP
    if(nodeflag(i, j, k) == 1)
        if(nodeflag(i - 1, j, k) == 1)
            if(nodeflag(i - 1, j - 1, k) == 1)
                if(nodeflag(i, j - 1, k) == 1)
                    if(nodeflag(i, j, k - 1) == 1)
                        if(nodeflag(i - 1, j, k - 1) == 1)
                            if(nodeflag(i - 1, j - 1, k - 1) == 1)
                                if(nodeflag(i, j - 1, k - 1) == 1)
                                {
                                    // 1
                                    tri[count][0] = vertice(i - 1, j - 1, k - 1);
                                    tri[count][1] = vertice(i - 1, j, k - 1);
                                    tri[count][2] = vertice(i - 1, j - 1, k);
                                    tri[count][3] = vertice(i, j - 1, k);
                                    ++count;

                                    // 2
                                    tri[count][0] = vertice(i - 1, j - 1, k - 1);
                                    tri[count][1] = vertice(i, j - 1, k - 1);
                                    tri[count][2] = vertice(i - 1, j, k - 1);
                                    tri[count][3] = vertice(i, j - 1, k);
                                    ++count;

                                    // 3
                                    tri[count][0] = vertice(i - 1, j, k - 1);
                                    tri[count][1] = vertice(i, j, k - 1);
                                    tri[count][2] = vertice(i, j - 1, k - 1);
                                    tri[count][3] = vertice(i, j - 1, k);
                                    ++count;

                                    // 4
                                    tri[count][0] = vertice(i, j, k - 1);
                                    tri[count][1] = vertice(i - 1, j, k - 1);
                                    tri[count][2] = vertice(i, j - 1, k);
                                    tri[count][3] = vertice(i, j, k);
                                    ++count;

                                    // 5
                                    tri[count][0] = vertice(i - 1, j, k - 1);
                                    tri[count][1] = vertice(i - 1, j, k);
                                    tri[count][2] = vertice(i, j, k);
                                    tri[count][3] = vertice(i, j - 1, k);
                                    ++count;

                                    // 6
                                    tri[count][0] = vertice(i - 1, j, k - 1);
                                    tri[count][1] = vertice(i - 1, j - 1, k);
                                    tri[count][2] = vertice(i, j - 1, k);
                                    tri[count][3] = vertice(i - 1, j, k);
                                    ++count;
                                }

    numtri = count;
}

