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

#include "fish_forcing.h"
#include "fdm.h"
#include "ghostcell.h"
#include "lexer.h"
#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <sys/stat.h>

fish_forcing::fish_forcing(lexer *p, ghostcell *pgc) : current(-1)
{
    std::ifstream in("fish_forces.dat");

    if(!in.good())
    {
        if(p->mpirank == 0)
            cout << "X 340: fish_forces.dat not found" << endl;

        pgc->final();
        exit(1);
    }

    std::string line;
    while(std::getline(in, line))
    {
        std::istringstream ss(line);
        std::string first;

        if(!(ss >> first) || first[0] == '#')
            continue;

        if(first == "t")
        {
            block b;
            ss >> b.t;
            blocks.push_back(b);
            continue;
        }

        if(blocks.empty())
        {
            block b;
            b.t = 0.0;
            blocks.push_back(b);
        }

        double v[6];
        v[0] = std::stod(first);
        for(int q = 1; q < 6; ++q)
            ss >> v[q];

        if(ss.fail())
            continue;

        block &b = blocks.back();
        b.x.push_back(v[0]);
        b.y.push_back(v[1]);
        b.z.push_back(v[2]);
        b.fx.push_back(v[3]);
        b.fy.push_back(v[4]);
        b.fz.push_back(v[5]);
    }

    if(p->mpirank == 0)
    {
        mkdir("./REEF3D_CFD_6DOF", 0777);
        logout.open("./REEF3D_CFD_6DOF/REEF3D_fish_forcing.dat");
        logout << "# X 340: the forces of the fish on the water from fish_forces.dat, the block acting from each time on" << endl;
        logout << "time \t block \t points \t Fx [N] \t Fy [N] \t Fz [N]" << endl;

        cout << "X 340: fish forcing, " << blocks.size() << " block(s) in fish_forces.dat" << endl;
    }
}

double fish_forcing::kernel(double dist) const
{
    return (dist <= 2.0) ? 0.25 * (1.0 + cos(PI * dist / 2.0)) : 0.0;
}

void fish_forcing::spread_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    // the last block that has begun
    int nb = -1;
    for(int n = 0; n < (int)blocks.size(); ++n)
        if(blocks[n].t <= p->simtime + 1.0e-12)
            nb = n;

    if(nb < 0)
        return;

    const block &b = blocks[nb];

    if(nb != current)
    {
        current = nb;

        if(p->mpirank == 0)
        {
            double F[3] = {0.0, 0.0, 0.0};
            for(size_t q = 0; q < b.x.size(); ++q)
            {
                F[0] += b.fx[q];
                F[1] += b.fy[q];
                F[2] += b.fz[q];
            }
            logout << p->simtime << " \t " << nb << " \t " << b.x.size() << " \t " << F[0] << " \t " << F[1] << " \t " << F[2] << endl;
        }
    }

    const double rho = p->W1;

    for(size_t q = 0; q < b.x.size(); ++q)
    {
        // as net_interface::dlm_cfd_spread: the faces of this grid only, the kernel per direction
        const int ii = p->posc_i(b.x[q]);
        const int jj = p->posc_j(b.y[q]);
        const int kk = p->posc_k(b.z[q]);

        const int i0 = MAX(ii - 2, p->imin), i1 = MIN(ii + 2, p->imin + p->imax - 1);
        const int j0 = MAX(jj - 2, p->jmin), j1 = MIN(jj + 2, p->jmin + p->jmax - 1);
        const int k0 = MAX(kk - 2, p->kmin), k1 = MIN(kk + 2, p->kmin + p->kmax - 1);

        if(i0 > i1 || j0 > j1 || k0 > k1)
            continue;

        const double dx = p->DXN[MAX(MIN(ii, p->imin + p->imax - 1), p->imin) + marge];
        const double dy = p->DYN[MAX(MIN(jj, p->jmin + p->jmax - 1), p->jmin) + marge];
        const double dz = p->DZN[MAX(MIN(kk, p->kmin + p->kmax - 1), p->kmin) + marge];

        double wxn[5], wxp[5], wyn[5], wyp[5], wzn[5], wzp[5];

        for(int i_it = i0; i_it <= i1; ++i_it)
        {
            wxn[i_it - i0] = kernel(fabs(p->XN[i_it + 1 + marge] - b.x[q]) / dx);
            wxp[i_it - i0] = kernel(fabs(p->XP[i_it + marge] - b.x[q]) / dx);
        }
        for(int j_it = j0; j_it <= j1; ++j_it)
        {
            wyn[j_it - j0] = kernel(fabs(p->YN[j_it + 1 + marge] - b.y[q]) / dy);
            wyp[j_it - j0] = kernel(fabs(p->YP[j_it + marge] - b.y[q]) / dy);
        }
        for(int k_it = k0; k_it <= k1; ++k_it)
        {
            wzn[k_it - k0] = kernel(fabs(p->ZN[k_it + 1 + marge] - b.z[q]) / dz);
            wzp[k_it - k0] = kernel(fabs(p->ZP[k_it + marge] - b.z[q]) / dz);
        }

        const double vol = rho * dx * dy * dz;

        for(int i_it = i0; i_it <= i1; ++i_it)
            for(int j_it = j0; j_it <= j1; ++j_it)
                for(int k_it = k0; k_it <= k1; ++k_it)
                {
                    a->Fext(i_it, j_it, k_it) += b.fx[q] * wxn[i_it - i0] * wyp[j_it - j0] * wzp[k_it - k0] / vol;
                    a->Gext(i_it, j_it, k_it) += b.fy[q] * wxp[i_it - i0] * wyn[j_it - j0] * wzp[k_it - k0] / vol;
                    a->Hext(i_it, j_it, k_it) += b.fz[q] * wxp[i_it - i0] * wyp[j_it - j0] * wzn[k_it - k0] / vol;
                }
    }

    pgc->start1(p, a->Fext, 10);
    pgc->start2(p, a->Gext, 11);
    pgc->start3(p, a->Hext, 12);
}
