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

#include"surfer_coupling.h"
#include"lexer.h"
#include"ghostcell.h"
#include"output_folder.h"
#include<mpi.h>
#include<cmath>
#include<fstream>
#include<sstream>
#include<iostream>
#include<algorithm>

//  surfer.dat, one keyword per line, "#" starts a comment:
//
//   surfer <name> x y skill [left | right] [mass kg] [board m]   one surfer that waits at x,y; its track, log and figure
//   lineup x1 x2 nx y1 y2 ny skill [skill ..]          nx x ny waiting places for each skill, for the rating of the break
//   outside d        places of the line-ups with less than d m of still water are left out (0)
//   start t          the surfers are in the water from t on (after the waves have built up)
//   waves h          lower waves pass (0.5 m)
//   window x1 x2 y1 y2   the part of the water the surfers see (all of it)
//   print dt         the figures as VTP every dt (0.1 s; 0: off)
//   log dt           the logs every dt (0.05 s)
//   record dt        the surface of the window into REEF3D-Surfer-wave.bin every dt (0: off): other surfers can be
//                    sent over the same waves afterwards (tools/surfer/surfer_replay)
//
// The skill is that of Hutt, Black & Mead (2001): 1 beginner .. 8 professional. The waves come in from the x- side.
// left and right are as seen by the surfer riding to the shore.

surfer_coupling::surfer_coupling(lexer *p, ghostcell *pgc)
{
    read(p,pgc);
}

surfer_coupling::~surfer_coupling()
{
}

void surfer_coupling::read(lexer *p, ghostcell *pgc)
{
    std::string content;
    int len = 0;
    if(p->mpirank==0)
    {
        std::ifstream f("surfer.dat");
        if(!f) len = -1;
        else
        {
            std::stringstream ss;
            ss<<f.rdbuf();
            content = ss.str();
            len = int(content.size());
        }
    }
    MPI_Bcast(&len,1,MPI_INT,0,pgc->mpi_comm);

    auto stop = [&](const std::string &s)
    {
        if(p->mpirank==0)
        std::cout<<"\n!!! Z 60: "<<s<<" !!!\n"<<std::endl;
        pgc->final(true);
        exit(1);
    };
    if(p->A10!=5) stop("surfers ride the waves of NHFLOW (A 10 5)");
    if(p->geo_curv==1 || p->geo_mb>0) stop("surfers need a Cartesian grid of one block (no G 50 curvilinear or multi-block grid)");
    if(len<0) stop("surfer.dat not found in the case directory");
    content.resize(len);
    if(len>0) MPI_Bcast(&content[0],len,MPI_CHAR,0,pgc->mpi_comm);

    auto water = [&](surfer_board &b) {b.rho = p->W1; b.g = std::fabs(p->W22);};     // before the table of the planing drag

    std::istringstream in(content);
    std::string line;
    int nl = 0;
    while(std::getline(in,line))
    {
        ++nl;
        const size_t h = line.find('#');
        if(h!=std::string::npos) line.resize(h);
        std::istringstream ss(line);
        std::string key;
        if(!(ss>>key)) continue;
        auto bad = [&]() {stop("surfer.dat, line " + std::to_string(nl) + ": " + line);};

        if(key=="surfer")
        {
            std::unique_ptr<surfer> q(new surfer);
            double sk;
            if(!(ss>>q->b.name>>q->b.hx>>q->b.hy>>sk) || sk<1.0 || sk>10.0) bad();
            std::string o;
            while(ss>>o)
            {
                if(o=="left") q->b.side = -1;
                else if(o=="right") q->b.side = 1;
                else if(o=="mass") {if(!(ss>>q->b.board.m) || q->b.board.m<=0.0) bad();}
                else if(o=="board") {if(!(ss>>q->b.Lboard) || q->b.Lboard<1.5 || q->b.Lboard>3.5) bad();}
                else bad();
            }
            water(q->b.board);
            q->b.setup(sk);
            S.push_back(std::move(q));
        }
        else if(key=="lineup")
        {
            double x1,x2,y1,y2,sk;
            int nx,ny;
            if(!(ss>>x1>>x2>>nx>>y1>>y2>>ny) || nx<1 || ny<1) bad();
            int ns = 0;
            while(ss>>sk)
            {
                if(sk<1.0 || sk>10.0) bad();
                ++ns;
                surfer_brain proto;
                water(proto.board);
                proto.setup(sk);
                for(int j=0; j<ny; ++j)
                for(int i=0; i<nx; ++i)
                {
                    std::unique_ptr<surfer> q(new surfer);
                    q->b = proto;
                    q->single = false;
                    q->b.hx = nx>1 ? x1+(x2-x1)*i/(nx-1) : 0.5*(x1+x2);
                    q->b.hy = ny>1 ? y1+(y2-y1)*j/(ny-1) : 0.5*(y1+y2);
                    q->b.name = "place";
                    S.push_back(std::move(q));
                }
            }
            if(ns==0) bad();
        }
        else if(key=="outside") {if(!(ss>>doutside)) bad();}
        else if(key=="start") {if(!(ss>>tstart)) bad();}
        else if(key=="waves") {if(!(ss>>hmin)) bad();}
        else if(key=="window") {if(!(ss>>wx0>>wx1>>wy0>>wy1)) bad();}
        else if(key=="print") {if(!(ss>>dtprint)) bad();}
        else if(key=="log") {if(!(ss>>dtlog)) bad();}
        else if(key=="record") {if(!(ss>>dtrec)) bad();}
        else bad();
    }
    if(S.empty() && dtrec<=0.0) stop("no surfer in surfer.dat");
    for(size_t n=0; n<S.size(); ++n)
    {
        S[n]->owner = int(n)%p->mpi_size;
        S[n]->b.Hmin = hmin;
    }
}

void surfer_coupling::start_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    W.grav = std::fabs(p->W22);
    if(!started) ini(p,d,pgc);

    const double t = p->simtime+p->dt;
    gather(p,d,pgc,t);
    record(t);
    breakline(t);

    if(t>=tstart)
    {
        for(auto &q : S)
        if(q->owner==p->mpirank) q->b.advance(W);

        rides(p,pgc);
        states(p,pgc,t);
    }
    if(t>=trate)
    {
        trate = t+5.0;
        rating(t);
    }
}
