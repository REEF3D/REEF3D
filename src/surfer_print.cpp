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

#include"surfer_coupling.h"
#include"surfer_figure.h"
#include"lexer.h"
#include"ghostcell.h"
#include<mpi.h>
#include<cmath>
#include<cstdio>
#include<cstdint>
#include<fstream>
#include<iomanip>
#include<iostream>
#include<algorithm>
#include<map>

// ---------------------------------------------------------------------------------------------------------------------
// where the waves start to break: in each row of the window (waves from the x- side) the first broken water of each
// wave; from that the breaker height, and by the rating the peel angle
// ---------------------------------------------------------------------------------------------------------------------
void surfer_coupling::breakline(double t)
{
    if(!W.ready()) return;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    if(rank!=0) return;

    std::ofstream f;
    for(int jj=0; jj<W.ny; ++jj)
    {
        const double y = W.y0+(jj+0.5)*W.dy;
        // white water in this row that is no thin swash; the outermost cells
        int ib = -1;
        for(int ii=2; ii<W.nx-2 && ib<0; ++ii)
        {
            const double x = W.x0+(ii+0.5)*W.dx;
            if(W.broken(x,y)>0.5 && W.depth(x,y)>0.3) ib = ii;
        }
        if(ib<0) continue;
        // a new breaker: after a while without, or farther out than the last one, which has gone on to the shore
        const double x = W.x0+(ib+0.5)*W.dx;
        const bool fresh = t-tlast[jj]>2.0 || x<xlast[jj]-3.0;
        tlast[jj] = t;
        xlast[jj] = x;
        if(!fresh) continue;

        const surfer_wave::view v = W.look(x,y,10.0);
        if(!v.ok || v.zc-v.zt<0.5*hmin) continue;
        // the slope of the bed over the last 10 m before the break point, along the way of the wave
        const double l = 10.0;
        const double sb = (W.depth(x-l*v.nx,y-l*v.ny)-W.depth(x,y))/l;
        brk.push_back({t,x,y,v.zc-v.zt,v.c,v.nx,v.ny,sb,W.depth(x,y)});
        if(!f.is_open()) f.open((outdir+"/REEF3D-Surfer-breakline.dat").c_str(),brk.size()==1 ? std::ios::trunc : std::ios::app);
        if(brk.size()==1) f<<"# time  x  y  wave_height[m]  crest_speed[m/s]  direction nx ny  bed_slope  still_water_depth[m]"<<std::endl;
        const onset &o = brk.back();
        f<<o.t<<" "<<o.x<<" "<<o.y<<" "<<o.H<<" "<<o.c<<" "<<o.nx<<" "<<o.ny<<" "<<o.slope<<" "<<o.depth<<"\n";
    }
}

void surfer_coupling::rides(lexer *p, ghostcell *pgc)
{
    std::vector<double> mine;
    for(size_t n=0; n<S.size(); ++n)
    {
        surfer &q = *S[n];
        if(q.owner!=p->mpirank) continue;
        for(; q.sent<q.b.rides.size(); ++q.sent)
        {
            const surfer_brain::ride &r = q.b.rides[q.sent];
            const double v[NR] = {double(n),double(r.end),r.t0,r.ts,r.t1,r.x0,r.y0,r.x1,r.y1,r.way,r.along,r.tsum,r.tsum>0.0 ? r.vsum/r.tsum : 0.0,
                                  r.vmax,r.H,r.slope,r.pocket,r.load,double(r.turns),double(r.dir),q.b.skill};
            mine.insert(mine.end(),v,v+NR);
        }
    }
    int m = int(mine.size()), tot = 0;
    MPI_Allreduce(&m,&tot,1,MPI_INT,MPI_SUM,pgc->mpi_comm);
    if(tot==0) return;
    std::vector<int> cnt(p->mpi_size), off(p->mpi_size,0);
    MPI_Gather(&m,1,MPI_INT,cnt.data(),1,MPI_INT,0,pgc->mpi_comm);
    for(int r=1; r<p->mpi_size; ++r) off[r] = off[r-1]+cnt[r-1];
    std::vector<double> got(p->mpirank==0 ? tot : 1);
    MPI_Gatherv(mine.data(),m,MPI_DOUBLE,got.data(),cnt.data(),off.data(),MPI_DOUBLE,0,pgc->mpi_comm);
    if(p->mpirank!=0) return;

    // in the order of the surfers, whatever the number of ranks
    std::vector<int> o(tot/NR);
    for(size_t c=0; c<o.size(); ++c) o[c] = int(c);
    std::stable_sort(o.begin(),o.end(),[&](int a, int b) {return got[NR*a]<got[NR*b];});

    std::ofstream f((outdir+"/REEF3D-Surfer-rides.dat").c_str(),std::ios::app);
    for(int c : o)
    {
        const double *v = &got[NR*c];
        const surfer &q = *S[size_t(v[0])];
        all.insert(all.end(),v,v+NR);
        f<<int(v[0])+1<<" "<<v[20]<<" "<<q.b.hx<<" "<<q.b.hy<<" "<<int(v[1]);
        for(int k=2; k<20; ++k) f<<" "<<std::setprecision(6)<<v[k];
        f<<"\n";
        if(q.single)
        {
            std::cout<<"Z 60: "<<std::fixed<<std::setprecision(1)<<v[4]<<" s, "<<q.b.name<<": ";
            if(v[11]>0.0) std::cout<<"rode "<<v[11]<<" s, "<<v[9]<<" m, up to "<<v[13]<<" m/s, ";
            std::cout<<surfer_brain::endname(int(v[1]))<<std::defaultfloat<<std::setprecision(6)<<std::endl;
        }
    }
}

void surfer_coupling::states(lexer *p, ghostcell *pgc, double t)
{
    const bool lg = dtlog>0.0 && t>=tlog-1.0e-10, pr = dtprint>0.0 && t>=tprint-1.0e-10;
    if(!lg && !pr) return;
    std::vector<int> id;
    for(size_t n=0; n<S.size(); ++n) if(S[n]->single) id.push_back(int(n));
    if(id.empty()) return;

    st.assign(NS*id.size(),0.0);
    for(size_t c=0; c<id.size(); ++c)
    {
        const surfer &q = *S[id[c]];
        if(q.owner!=p->mpirank) continue;
        const surfer_board &b = q.b.board;
        const double v[NS] = {b.x,b.y,b.z,b.vx,b.vy,b.vz,double(q.b.state()),b.lean*180.0/PI,b.nload,b.Vr,b.drag,b.trim*180.0/PI,
                              q.b.margin[0],q.b.margin[1],q.b.hdown,q.b.V.ok ? q.b.V.c : 0.0,q.b.V.ok ? q.b.V.zc-q.b.V.zt : 0.0,double(q.b.lines)};
        std::copy(v,v+NS,&st[NS*c]);
    }
    MPI_Allreduce(MPI_IN_PLACE,st.data(),int(st.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    if(lg)
    {
        tlog = t+dtlog;
        if(p->mpirank==0)
        for(size_t c=0; c<id.size(); ++c)
        {
            std::ofstream f((outdir+"/REEF3D-Surfer-"+S[id[c]]->b.name+".dat").c_str(),std::ios::app);
            f<<std::setprecision(7)<<t;
            for(int k=0; k<NS; ++k) f<<" "<<st[NS*c+k];
            f<<"\n";
        }
    }
    if(pr)
    {
        tprint = t+dtprint;
        if(p->mpirank==0) print_figures(p,t);
        ++count;
    }
}

void surfer_coupling::print_figures(lexer *p, double t)
{
    surfer_figure g;
    std::vector<float> id;
    size_t c = 0;
    for(size_t n=0; n<S.size(); ++n)
    {
        if(!S[n]->single) continue;
        const double *s = &st[NS*c++];
        const surfer_wave::point q = W.still(s[0],s[1]);
        surfer_figure::state a;
        a.x = s[0]; a.y = s[1]; a.z = s[2];
        const double v = std::hypot(s[3],s[4]);
        const int m = int(std::lround(s[6]));
        a.mode = m==surfer_brain::PADDLING ? 1 : (m==surfer_brain::STANDING_UP || m==surfer_brain::RIDING ? 2 : 0);
        if(v>0.8 && a.mode>0) {a.hx = s[3]/v; a.hy = s[4]/v;}
        a.sx = q.zx; a.sy = q.zy;
        a.lean = s[7]*PI/180.0; a.load = s[8];
        a.trim = a.mode==2 ? s[11]*PI/180.0 : 0.0;
        a.stand = m==surfer_brain::RIDING ? 1.0 : 0.4;
        a.t = t; a.Lb = S[n]->b.board.Lb;
        g.add(a);
        id.resize(g.part.size(),float(n+1));
    }
    const size_t np = g.part.size(), nt = g.tri.size()/3;
    std::vector<float> part(g.part.begin(),g.part.end());
    std::vector<int32_t> conn(g.tri.begin(),g.tri.end()), offs(nt);
    for(size_t k=0; k<nt; ++k) offs[k] = int32_t(3*(k+1));

    char name[300];
    std::snprintf(name,sizeof(name),"%s/REEF3D-Surfer-%08d.vtp",outdir.c_str(),count);
    std::ofstream f(name,std::ios::binary);
    size_t o = 0;
    auto da = [&](const char *type, const char *nm, int nc, size_t bytes)
    {
        f<<"<DataArray type=\""<<type<<"\" Name=\""<<nm<<"\" NumberOfComponents=\""<<nc<<"\" format=\"appended\" offset=\""<<o<<"\"/>\n";
        o += 4+bytes;
    };
    f<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n<PolyData>\n"
     <<"<FieldData>\n<DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\">"<<std::setprecision(10)<<t<<"</DataArray>\n</FieldData>\n"
     <<"<Piece NumberOfPoints=\""<<np<<"\" NumberOfPolys=\""<<nt<<"\">\n<PointData>\n";
    da("Float32","surfer",1,4*np); da("Float32","part",1,4*np);
    f<<"</PointData>\n<Points>\n"; da("Float32","Points",3,12*np);
    f<<"</Points>\n<Polys>\n"; da("Int32","connectivity",1,4*conn.size()); da("Int32","offsets",1,4*offs.size());
    f<<"</Polys>\n</Piece>\n</PolyData>\n<AppendedData encoding=\"raw\">\n_";
    auto put = [&](const void *a, size_t bytes)
    {
        const int32_t nb = int32_t(bytes);
        f.write(reinterpret_cast<const char*>(&nb),4);
        f.write(static_cast<const char*>(a),std::streamsize(bytes));
    };
    put(id.data(),4*np); put(part.data(),4*np); put(g.xyz.data(),12*np); put(conn.data(),4*conn.size()); put(offs.data(),4*offs.size());
    f<<"\n</AppendedData>\n</VTKFile>\n";
}

// ---------------------------------------------------------------------------------------------------------------------
// how surfable is the break: the peel angle of the breaking crest, and for each skill what the line-up made of it
// ---------------------------------------------------------------------------------------------------------------------
void surfer_coupling::rating(double t)
{
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    if(rank!=0) return;

    std::ofstream f((outdir+"/REEF3D-Surfer-rating.dat").c_str());
    f<<"# rating of the break after "<<t<<" s\n";

    // peel angle: the line of first breaking against the crest. The onsets within 6 m of a place along the crest and 3 s
    std::vector<double> al, H, xi;
    for(const onset &o : brk)
    {
        if(o.t<tstart) continue;
        double n = 0.0, ss = 0.0, sn = 0.0, s2 = 0.0, sp = 0.0;
        for(const onset &q : brk)
        {
            const double s = -(q.x-o.x)*o.ny+(q.y-o.y)*o.nx, r = (q.x-o.x)*o.nx+(q.y-o.y)*o.ny;
            if(std::fabs(s)>6.0 || std::fabs(q.t-o.t)>3.0) continue;
            n += 1.0; ss += s; sn += r; s2 += s*s; sp += s*r;
        }
        const double det = n*s2-ss*ss;
        if(n<5.0 || det<1.0e-6) continue;
        al.push_back(std::atan(std::fabs((n*sp-ss*sn)/det))*180.0/PI);
        H.push_back(o.H);
        xi.push_back(o.slope);
    }
    auto med = [](std::vector<double> a, double q)
    {
        if(a.empty()) return 0.0;
        std::sort(a.begin(),a.end());
        return a[std::min(a.size()-1,size_t(q*a.size()))];
    };
    f<<"# breaker height [m] (median) "<<med(H,0.5)<<"\n# peel angle [deg] (10 %, median, 90 %) "<<med(al,0.1)<<" "<<med(al,0.5)<<" "<<med(al,0.9)
     <<"\n# bed slope along the wave before the break point (median) "<<med(xi,0.5)<<"\n";

    // the line-up: for each skill; a ride counts from 3 s on the open face, with the broken water
    // within 4 m for some of it (not on what is left of a wave behind the reef)
    const double tgood = 3.0;
    struct sum {int n = 0, stood = 0, made = 0, dived = 0, caught = 0, washed = 0, missed = 0; std::vector<double> T, L, V;};
    std::map<double,sum> K;
    std::map<double,int> places;
    std::map<double,std::map<size_t,double>> best, way;
    for(size_t n=0; n<S.size(); ++n) ++places[S[n]->b.skill];
    for(size_t c=0; c+NR<=all.size(); c+=NR)
    {
        const double *v = &all[c];
        sum &k = K[v[20]];
        const int e = int(v[1]);
        ++k.n;
        if(v[3]>0.0) ++k.stood;
        if(v[16]>0.0) {k.T.push_back(v[11]); k.L.push_back(v[9]); k.V.push_back(v[13]);}
        const double T = v[16]>0.0 ? v[11] : 0.0;
        if(T>=tgood) ++k.made;
        if(e==surfer_brain::DIVED || e==surfer_brain::FELL) ++k.dived;
        if(e==surfer_brain::CAUGHT) ++k.caught;
        if(e==surfer_brain::WASHED) ++k.washed;
        if(e==surfer_brain::MISSED) ++k.missed;
        double &b = best[v[20]][size_t(v[0])];
        if(T>=b) {b = T; way[v[20]][size_t(v[0])] = v[9];}
    }
    f<<"# skill  waiting_places  waves_paddled  stood_up  rides_of_3_s  places_with_a_ride_of_3_s[%]  best_tenth_of_the_places:_time[s] _length[m]"
     <<"  longest_ride[s] [m]  highest_speed[m/s]  dived_or_fell  caught  washed  missed\n";
    for(auto &q : K)
    {
        const sum &k = q.second;
        std::vector<std::pair<double,double>> B;
        int good = 0;
        for(auto &b : best[q.first]) {B.push_back({b.second,way[q.first][b.first]}); if(b.second>=tgood) ++good;}
        std::sort(B.rbegin(),B.rend());
        const int np = places[q.first], nt = std::max(1,(np+9)/10);
        double top = 0.0, len = 0.0;
        for(int i=0; i<nt && i<int(B.size()); ++i) {top += B[i].first/nt; len += B[i].second/nt;}
        auto mx = [](const std::vector<double> &a) {return a.empty() ? 0.0 : *std::max_element(a.begin(),a.end());};
        f<<q.first<<" "<<np<<" "<<k.n<<" "<<k.stood<<" "<<k.made<<" "<<100.0*good/np<<" "<<top<<" "<<len<<" "<<mx(k.T)<<" "<<mx(k.L)<<" "<<mx(k.V)
         <<" "<<k.dived<<" "<<k.caught<<" "<<k.washed<<" "<<k.missed<<"\n";
    }
}

void surfer_coupling::record(double t)
{
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    if(rank!=0 || dtrec<=0.0 || t<trec-1.0e-10) return;
    trec = t+dtrec;
    std::ofstream f((outdir+"/REEF3D-Surfer-wave.bin").c_str(),nrec==0 ? (std::ios::binary|std::ios::trunc) : (std::ios::binary|std::ios::app));
    if(nrec==0)
    {
        const int32_t h[4] = {0x53555246,1,W.nx,W.ny};
        const double r[4] = {W.x0,W.y0,W.dx,W.dy};
        f.write(reinterpret_cast<const char*>(h),sizeof(h));
        f.write(reinterpret_cast<const char*>(r),sizeof(r));
        f.write(reinterpret_cast<const char*>(W.zb.data()),std::streamsize(4*W.zb.size()));
    }
    f.write(reinterpret_cast<const char*>(&t),8);
    f.write(reinterpret_cast<const char*>(buf.data()),std::streamsize(4*buf.size()));
    ++nrec;
}
