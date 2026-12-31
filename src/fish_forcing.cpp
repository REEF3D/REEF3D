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

#include"fish_forcing.h"
#include"fish_cage.h"
#include"lexer.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include<sstream>
#include<string>
#include<cmath>
#include<cstdio>
#include<sys/stat.h>

fish_forcing::fish_forcing(lexer *p, ghostcell *pgc) : current(-1)
{
    std::ifstream in("fish_forces.dat");

    if(!in.good())
    {
        if(p->mpirank==0)
        cout<<"X 340: fish_forces.dat not found"<<endl;

        pgc->final(true);
        exit(1);
    }

    std::string line;
    while(std::getline(in,line))
    {
        std::istringstream ss(line);
        std::string first;

        if(!(ss>>first) || first[0]=='#')
        continue;

        if(first=="t")
        {
            block b;
            ss>>b.t;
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
        for(int q=1; q<6; ++q)
        ss>>v[q];

        if(ss.fail())
        continue;

        block &b = blocks.back();
        b.x.insert(b.x.end(),v,v+3);
        b.f.insert(b.f.end(),v+3,v+6);
    }

    if(p->mpirank==0)
    {
        mkdir("./REEF3D_CFD_6DOF",0777);
        if(reefckpt_open(logout,"./REEF3D_CFD_6DOF/REEF3D_fish_forcing.dat",p->I45))   // I 45: continued
        {
        logout<<"# X 340: the forces of the fish on the water from fish_forces.dat, the block acting from each time on"<<endl;
        logout<<"time \t block \t points \t Fx [N] \t Fy [N] \t Fz [N]"<<endl;
        }

        cout<<"X 340: fish forcing, "<<blocks.size()<<" block(s) in fish_forces.dat"<<endl;
    }
}

void fish_forcing::update(lexer *p)
{
    // the last block that has begun
    int nb = -1;
    for(int n=0; n<(int)blocks.size(); ++n)
    if(blocks[n].t <= p->simtime + 1.0e-12)
    nb = n;

    const fish_cage *cage = fish_cage::instance();
    const long mv = cage!=nullptr ? cage->moves() : 0;

    if(nb<0 || (nb==current && mv==moves))
    return;

    const block &b = blocks[nb];

    if(nb!=current && p->mpirank==0)
    {
        double F[3] = {0.0,0.0,0.0};
        for(size_t q=0; q<b.f.size(); ++q)
        F[q%3] += b.f[q];
        logout<<p->simtime<<" \t "<<nb<<" \t "<<b.x.size()/3<<" \t "<<F[0]<<" \t "<<F[1]<<" \t "<<F[2]<<endl;
    }
    current = nb;
    moves = mv;

    std::vector<double> x = b.x;
    if(cage!=nullptr)
    for(size_t q=0; q<x.size(); q+=3)
    cage->carry(&x[q]);

    sink.set(std::move(x),b.f);
}
