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

// Other surfers over waves that NHFLOW has computed already (Z 60, "record dt" in surfer.dat):
//
//   g++ -std=c++20 -O3 -march=native -fopenmp -I../../src surfer_replay.cpp ../../src/surfer_wave.cpp ../../src/surfer_board.cpp ../../src/surfer_brain.cpp
//       ../../src/surfer_figure.cpp -I../../ThirdParty/eigen-5.0.0 -o surfer_replay
//   ./surfer_replay [-d depth] REEF3D-Surfer-wave.bin rides.dat t_start x1 x2 nx y1 y2 ny skill [skill ..]
//   ./surfer_replay REEF3D-Surfer-wave.bin rides.dat t_start one x y skill track.dat [figure.bin]   one surfer, its track and figure
//
// -d: waiting places with less still water are left out. The rides come out as in REEF3D-Surfer-rides.dat.

#include"surfer_brain.h"
#include"surfer_figure.h"
#include<cstdio>
#include<cstdint>
#include<cstdlib>
#include<cstring>
#include<fstream>
#include<iostream>
#include<cmath>

int main(int argc, char **argv)
{
    // places with less still water than this are left out
    double dmin = 0.0;
    if(argc>2 && std::strcmp(argv[1],"-d")==0) {dmin = std::atof(argv[2]); argc -= 2; argv += 2;}
    if(argc<8) {std::cout<<"surfer_replay [-d depth] wave.bin rides.dat t_start x1 x2 nx y1 y2 ny skill [skill ..] | one x y skill track.dat [figure.bin]"<<std::endl; return 1;}
    std::ifstream f(argv[1],std::ios::binary);
    int32_t h[4]; double r[4];
    f.read(reinterpret_cast<char*>(h),sizeof(h));
    f.read(reinterpret_cast<char*>(r),sizeof(r));
    if(!f || h[0]!=0x53555246) {std::cout<<"no recording: "<<argv[1]<<std::endl; return 1;}
    surfer_wave W;
    W.size(h[2],h[3],r[0],r[1],r[2],r[3]);
    const size_t n = size_t(h[2])*h[3];
    std::vector<float> zb(n), b(5*n);
    f.read(reinterpret_cast<char*>(zb.data()),std::streamsize(4*n));
    W.bed(zb);

    const double ts = std::atof(argv[3]);
    std::vector<surfer_brain> S;
    const bool one = std::strcmp(argv[4],"one")==0;
    if(one)
    {
        surfer_brain q;
        q.setup(std::atof(argv[7]));
        q.name = "one"; q.hx = std::atof(argv[5]); q.hy = std::atof(argv[6]);
        S.push_back(q);
    }
    else
    {
        const double x1 = std::atof(argv[4]), x2 = std::atof(argv[5]), y1 = std::atof(argv[7]), y2 = std::atof(argv[8]);
        const int nx = std::atoi(argv[6]), ny = std::atoi(argv[9]);
        for(int a=10; a<argc; ++a)
        {
            surfer_brain q;
            q.setup(std::atof(argv[a]));
            for(int j=0; j<ny; ++j)
            for(int i=0; i<nx; ++i)
            {
                q.hx = nx>1 ? x1+(x2-x1)*i/(nx-1) : x1;
                q.hy = ny>1 ? y1+(y2-y1)*j/(ny-1) : y1;
                q.name = "place";
                if(W.depth(q.hx,q.hy)>=dmin) S.push_back(q);
            }
        }
    }
    for(surfer_brain &q : S) q.Hmin = 0.5;

    std::ofstream tr;
    if(one && argc>8) tr.open(argv[8]);
    std::ofstream fg;
    if(one && argc>9) fg.open(argv[9],std::ios::binary);
    double t;
    while(f.read(reinterpret_cast<char*>(&t),8) && f.read(reinterpret_cast<char*>(b.data()),std::streamsize(20*n)))
    {
        surfer_wave::frame &q = W.next();
        for(size_t c=0; c<n; ++c) {q.eta[c] = b[5*c]; q.u[c] = b[5*c+1]; q.v[c] = b[5*c+2]; q.w[c] = b[5*c+3]; q.brk[c] = b[5*c+4];}
        W.push(t);
        if(t<ts) continue;
        #pragma omp parallel for schedule(dynamic)
        for(size_t c=0; c<S.size(); ++c) S[c].advance(W);
        if(tr.is_open())
        {
            const surfer_brain &a = S[0];
            const surfer_board &d = a.board;
            tr<<t<<" "<<d.x<<" "<<d.y<<" "<<d.z<<" "<<d.vx<<" "<<d.vy<<" "<<d.vz<<" "<<a.state()<<" "<<d.lean*57.29578<<" "<<d.nload<<" "<<d.Vr<<" "<<d.drag<<" "
              <<d.trim*57.29578<<" "<<a.margin[0]<<" "<<a.margin[1]<<" "<<a.hdown<<" "<<a.V.c<<" "<<a.V.zc-a.V.zt<<" "<<a.lines<<"\n";
        }
        if(fg.is_open())
        {
            // per output: time, numbers of points and triangles, points (float), part of each point and triangles (int)
            const surfer_figure::state p = surfer_pose(S[0],W,t);
            surfer_figure m;
            m.add(p);
            const int32_t c[2] = {int32_t(m.part.size()),int32_t(m.tri.size()/3)};
            fg.write(reinterpret_cast<const char*>(&t),8);
            fg.write(reinterpret_cast<const char*>(c),8);
            fg.write(reinterpret_cast<const char*>(m.xyz.data()),std::streamsize(4*m.xyz.size()));
            fg.write(reinterpret_cast<const char*>(m.part.data()),std::streamsize(4*m.part.size()));
            fg.write(reinterpret_cast<const char*>(m.tri.data()),std::streamsize(4*m.tri.size()));
        }
    }
    std::ofstream g(argv[2]);
    g<<"# surfer  skill  place_x place_y  end  t_paddle t_stand t_end  x y stand  x y end  length  along_crest  time  v_mean v_max  wave_height  steepest_slope  time_in_pocket  max_load  turns  direction\n";
    for(const surfer_brain &q : S)
    for(const surfer_brain::ride &a : q.rides)
    g<<int(&q-&S[0])+1<<" "<<q.skill<<" "<<q.hx<<" "<<q.hy<<" "<<a.end<<" "<<a.t0<<" "<<a.ts<<" "<<a.t1<<" "<<a.x0<<" "<<a.y0<<" "<<a.x1<<" "<<a.y1<<" "
     <<a.way<<" "<<a.along<<" "<<a.tsum<<" "<<(a.tsum>0.0 ? a.vsum/a.tsum : 0.0)<<" "<<a.vmax<<" "<<a.H<<" "<<a.slope<<" "<<a.pocket<<" "<<a.load<<" "<<a.turns<<" "<<a.dir<<"\n";
    return 0;
}
