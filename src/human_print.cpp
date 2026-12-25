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

#include"human_coupling.h"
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
#include"runlog.h"
#include"lagoon_store.h"
#include"output_folder.h"

// -----------------------------------------------------------------------------------------------------------------
// falls, swimming, arrivals; the state of the persons at the end of the step
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::events(lexer *p, ghostcell *pgc)
{
    ps.assign(NL*P.size(),0.0);

    for(size_t n=0; n<P.size(); ++n)
    {
        person &q = *P[n];
        if(q.owner!=p->mpirank) continue;
        const human_body &b = q.body;
        double *s = &ps[NL*n];
        const double v[NL] = {b.com(0),b.com(1),b.com(2),b.vcom(0),b.vcom(1),b.vcom(2),b.heading()*180.0/PI,double(q.motor.mode()),
                              double(q.alive ? q.brain.act() : human_brain::GONE),q.brain.depth(),q.brain.current()(0),q.brain.current()(1),
                              b.Fw(0),b.Fw(1),b.Fw(2),b.Fb(2),b.footload[0],b.footload[1],b.bodyload,q.motor.margin,q.motor.lean,
                              b.power,q.under,q.reserve,double(q.motor.falls()),double(q.motor.steps()),q.way,q.undermax,q.undersum,q.hvmax,
                              b.workpos,q.brain.tstart()<1.0e19 ? q.brain.tstart() : -1.0,q.alive ? 1.0 : 0.0,b.Mw(0)*0.0};
        std::copy(v,v+NL,s);
    }
    MPI_Allreduce(MPI_IN_PLACE,ps.data(),int(ps.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    if(p->mpirank!=0) return;

    std::ofstream ev;
    const double t = p->simtime + p->dt;
    for(size_t n=0; n<P.size(); ++n)
    {
        person &q = *P[n];
        const double *s = &ps[NL*n];
        const int mode = int(std::lround(s[7])), act = int(std::lround(s[8]));
        auto write = [&](const char *what)
        {
            if(!ev.is_open()) ev.open((outdir + "/REEF3D-Human-events.dat").c_str(),std::ios::app);
            const double U = std::hypot(s[10],s[11]);
            ev<<std::fixed<<std::setprecision(3)<<t<<" \t "<<q.name<<" \t "<<what<<" \t "<<s[0]<<" \t "<<s[1]<<" \t "<<s[9]<<" \t "<<U<<" \t "<<s[9]*U<<std::endl;
            std::cout<<"Z 50: "<<std::fixed<<std::setprecision(2)<<t<<" s, "<<q.name<<" "<<what<<" (depth "<<s[9]<<" m, "<<U<<" m/s)"<<std::defaultfloat<<std::setprecision(6)<<std::endl;
        };
        if(mode!=q.lastmode)
        {
            if(mode==human_motor::FALL) write("falls");
            if(mode==human_motor::GETUP) write("gets_up");
            if(mode==human_motor::SWIM) write("swims");
            if((q.lastmode==human_motor::GETUP || q.lastmode==human_motor::SWIM) && (mode==human_motor::STAND || mode==human_motor::WALK)) write("stands_again");
            q.lastmode = mode;
        }
        if(act!=q.lastact)
        {
            if(act==human_brain::GOING && (q.lastact==human_brain::WAITING || q.lastact<0)) write("starts");
            if(act==human_brain::BRACING) write("braces");
            if(act==human_brain::ARRIVED) write("arrives");
            if(act==human_brain::GONE) write("swept_out");
            q.lastact = act;
        }
    }
}

void human_coupling::print_log(lexer *p, ghostcell *pgc)
{
    const double t = p->simtime + p->dt;
    if(dtlog<=0.0 || t<tlog-1.0e-10) return;
    tlog = t + dtlog;
    if(p->mpirank!=0) return;

    for(size_t n=0; n<P.size(); ++n)
    {
        const double *s = &ps[NL*n];
        if(s[32]<0.5) continue;
        std::ofstream f((outdir + "/REEF3D-Human-" + P[n]->name + ".dat").c_str(),std::ios::app);
        f<<std::setprecision(7)<<t;
        for(int k=0; k<7; ++k) f<<" "<<s[k];
        f<<" "<<int(std::lround(s[7]))<<" "<<int(std::lround(s[8]));
        for(int k=9; k<26; ++k) f<<" "<<s[k];
        f<<"\n";
    }
}

// -----------------------------------------------------------------------------------------------------------------
// the skin: rings around the segments, blended at the joints
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::skin_ini()
{
    typedef human_body HB;
    typedef Eigen::Vector3d vec;
    enum {SKIN, SHIRT, TROUSERS, SHOES, HAIR};
    int chain = 0;
    // z along the segment, x offset forward, half widths a (ea) and b (eb), as fractions of the height
    auto R = [&](int s, double x, double z, double a, double b, const vec &ea, const vec &eb, int part)
    {
        ring r; r.s = s; r.s2 = -1; r.w = 0.0; r.x = vec(x,0.0,z); r.x2 = r.x; r.ea = ea; r.eb = eb; r.a = a; r.b = b; r.part = part; r.chain = chain;
        rings.push_back(r);
    };
    // a ring between two segments
    auto J = [&](int s, double z, int s2, double z2, double a, double b, const vec &ea, const vec &eb, int part)
    {
        R(s,0.0,z,a,b,ea,eb,part);
        rings.back().s2 = s2; rings.back().x2 = vec(0.0,0.0,z2); rings.back().w = 0.5;
    };
    const vec X = vec::UnitX(), Y = vec::UnitY(), Z = vec::UnitZ();

    // trunk, neck, head
    R(HB::PELVIS,0.0,-0.062,0.012,0.012,X,Y,TROUSERS);
    R(HB::PELVIS,0.0,-0.052,0.045,0.055,X,Y,TROUSERS);
    R(HB::PELVIS,-0.004,-0.025,0.064,0.092,X,Y,TROUSERS);
    R(HB::PELVIS,-0.004,0.010,0.064,0.098,X,Y,TROUSERS);
    R(HB::PELVIS,0.0,0.045,0.058,0.090,X,Y,TROUSERS);
    J(HB::PELVIS,0.070,HB::THORAX,0.000,0.054,0.083,X,Y,SHIRT);
    R(HB::THORAX,0.0,0.035,0.054,0.081,X,Y,SHIRT);
    R(HB::THORAX,0.0,0.080,0.059,0.088,X,Y,SHIRT);
    R(HB::THORAX,0.003,0.130,0.066,0.098,X,Y,SHIRT);
    R(HB::THORAX,0.003,0.175,0.064,0.106,X,Y,SHIRT);
    R(HB::THORAX,0.0,0.205,0.052,0.102,X,Y,SHIRT);
    R(HB::THORAX,-0.002,0.225,0.040,0.066,X,Y,SHIRT);
    J(HB::THORAX,0.238,HB::HEAD,0.004,0.034,0.036,X,Y,SKIN);
    R(HB::HEAD,0.0,0.022,0.032,0.032,X,Y,SKIN);
    R(HB::HEAD,0.012,0.036,0.038,0.033,X,Y,SKIN);
    R(HB::HEAD,0.014,0.055,0.048,0.038,X,Y,SKIN);
    R(HB::HEAD,0.012,0.080,0.054,0.043,X,Y,SKIN);
    R(HB::HEAD,0.010,0.105,0.057,0.045,X,Y,SKIN);
    R(HB::HEAD,0.006,0.112,0.058,0.046,X,Y,HAIR);
    R(HB::HEAD,0.004,0.135,0.052,0.041,X,Y,HAIR);
    R(HB::HEAD,0.004,0.154,0.034,0.027,X,Y,HAIR);
    R(HB::HEAD,0.004,0.163,0.006,0.005,X,Y,HAIR);
    ++chain;

    for(int k=0; k<2; ++k)
    {
        const int ua = k==0 ? HB::UARM_R : HB::UARM_L, fa = k==0 ? HB::FARM_R : HB::FARM_L;
        const int th = k==0 ? HB::THIGH_R : HB::THIGH_L, sh = k==0 ? HB::SHANK_R : HB::SHANK_L, fo = k==0 ? HB::FOOT_R : HB::FOOT_L;

        R(ua,0.0,0.030,0.006,0.006,X,Y,SHIRT);
        R(ua,0.0,0.022,0.022,0.019,X,Y,SHIRT);
        R(ua,0.0,0.000,0.031,0.029,X,Y,SHIRT);
        R(ua,0.0,-0.045,0.030,0.027,X,Y,SHIRT);
        R(ua,0.0,-0.100,0.026,0.023,X,Y,SHIRT);
        R(ua,0.0,-0.112,0.024,0.021,X,Y,SKIN);
        R(ua,0.0,-0.160,0.021,0.019,X,Y,SKIN);
        J(ua,-0.186,fa,0.0,0.021,0.019,X,Y,SKIN);
        R(fa,0.0,-0.030,0.022,0.020,X,Y,SKIN);
        R(fa,0.0,-0.075,0.019,0.017,X,Y,SKIN);
        R(fa,0.0,-0.130,0.014,0.011,X,Y,SKIN);
        R(fa,0.0,-0.150,0.014,0.010,X,Y,SKIN);
        R(fa,0.002,-0.172,0.023,0.009,X,Y,SKIN);
        R(fa,0.002,-0.205,0.022,0.008,X,Y,SKIN);
        R(fa,0.0,-0.240,0.015,0.006,X,Y,SKIN);
        R(fa,0.0,-0.253,0.004,0.002,X,Y,SKIN);
        ++chain;

        R(th,0.0,0.030,0.030,0.024,X,Y,TROUSERS);
        R(th,0.0,0.000,0.055,0.047,X,Y,TROUSERS);
        R(th,0.0,-0.040,0.056,0.050,X,Y,TROUSERS);
        R(th,0.002,-0.100,0.050,0.046,X,Y,TROUSERS);
        R(th,0.002,-0.170,0.041,0.038,X,Y,TROUSERS);
        R(th,0.002,-0.220,0.036,0.034,X,Y,TROUSERS);
        J(th,-0.245,sh,0.0,0.036,0.033,X,Y,TROUSERS);
        R(sh,-0.002,-0.030,0.034,0.032,X,Y,TROUSERS);
        R(sh,-0.007,-0.080,0.036,0.033,X,Y,TROUSERS);
        R(sh,-0.006,-0.140,0.030,0.028,X,Y,TROUSERS);
        R(sh,-0.002,-0.200,0.024,0.023,X,Y,TROUSERS);
        R(sh,0.0,-0.236,0.023,0.022,X,Y,TROUSERS);
        R(sh,0.0,-0.242,0.018,0.017,X,Y,SHOES);
        R(sh,0.0,-0.255,0.015,0.014,X,Y,SHOES);
        ++chain;

        // the shoe: rings along the foot
        R(fo,-0.044,-0.020,0.004,0.005,Y,Z,SHOES);
        R(fo,-0.040,-0.021,0.016,0.015,Y,Z,SHOES);
        R(fo,-0.024,-0.016,0.021,0.023,Y,Z,SHOES);
        R(fo,0.004,-0.013,0.022,0.026,Y,Z,SHOES);
        R(fo,0.032,-0.022,0.024,0.017,Y,Z,SHOES);
        R(fo,0.065,-0.027,0.028,0.012,Y,Z,SHOES);
        R(fo,0.095,-0.029,0.025,0.010,Y,Z,SHOES);
        R(fo,0.110,-0.031,0.015,0.008,Y,Z,SHOES);
        R(fo,0.115,-0.032,0.003,0.003,Y,Z,SHOES);
        ++chain;
    }
}

void human_coupling::print_surface(lexer *p, ghostcell *pgc)
{
    const double t = p->simtime + p->dt;
    if(dtprint<=0.0 || t<tprint-1.0e-10) return;
    tprint = t + dtprint - std::fmod(t,dtprint)*0.0;
    if(rings.empty()) skin_ini();

    const size_t nr = rings.size(), np = nr*nside;
    std::vector<float> xyz(3*np*P.size(),0.0f), vel(3*np*P.size(),0.0f);

    for(size_t n=0; n<P.size(); ++n)
    {
        const person &q = *P[n];
        if(q.owner!=p->mpirank) continue;
        const human_body &b = q.body;
        const double H = b.H, w = std::sqrt(b.M/(24.5*H*H));
        for(size_t r=0; r<nr; ++r)
        {
            const ring &G = rings[r];
            const human_body::segment &S = b.seg[G.s];
            Eigen::Vector3d c = S.x+S.R*(H*G.x), ea = S.R*G.ea, eb = S.R*G.eb;
            if(G.s2>=0)
            {
                const human_body::segment &T = b.seg[G.s2];
                c = (1.0-G.w)*c+G.w*(T.x+T.R*(H*G.x2));
                ea = ((1.0-G.w)*ea+G.w*(T.R*G.ea)).normalized();
                eb = ((1.0-G.w)*eb+G.w*(T.R*G.eb)).normalized();
            }
            const double f = (G.s==human_body::HEAD || G.part==3) ? 1.0 : w;
            for(int a=0; a<nside; ++a)
            {
                const double th = 2.0*PI*a/nside;
                const Eigen::Vector3d x = c + H*f*(G.a*std::cos(th)*ea + G.b*std::sin(th)*eb);
                const Eigen::Vector3d u = b.point_vel(G.s,x);
                for(int k=0; k<3; ++k)
                {
                    xyz[3*(np*n+r*nside+a)+k] = float(x(k));
                    vel[3*(np*n+r*nside+a)+k] = float(u(k));
                }
            }
        }
    }
    std::vector<float> xg, vg;
    if(p->mpirank==0) {xg.resize(xyz.size()); vg.resize(vel.size());}
    MPI_Reduce(xyz.data(),xg.data(),int(xyz.size()),MPI_FLOAT,MPI_SUM,0,pgc->mpi_comm);
    MPI_Reduce(vel.data(),vg.data(),int(vel.size()),MPI_FLOAT,MPI_SUM,0,pgc->mpi_comm);

    if(p->mpirank!=0) {++count; return;}

    // those still in the domain
    std::vector<int32_t> conn, offs, id, part, act;
    std::vector<float> xo, vo;
    int32_t base = 0;
    for(size_t n=0; n<P.size(); ++n)
    {
        if(ps[NL*n+32]<0.5) continue;
        xo.insert(xo.end(),xg.begin()+3*np*n,xg.begin()+3*np*(n+1));
        vo.insert(vo.end(),vg.begin()+3*np*n,vg.begin()+3*np*(n+1));
        for(size_t r=0; r<nr; ++r)
        for(int a=0; a<nside; ++a)
        {
            id.push_back(int32_t(n+1));
            part.push_back(int32_t(rings[r].part));
            act.push_back(int32_t(std::lround(ps[NL*n+8])));
        }
        for(size_t r=0; r+1<nr; ++r)
        if(rings[r].chain==rings[r+1].chain)
        for(int a=0; a<nside; ++a)
        {
            const int32_t a1 = (a+1)%nside, o0 = base+int32_t(r*nside), o1 = o0+nside;
            conn.push_back(o0+a); conn.push_back(o0+a1); conn.push_back(o1+a1);
            offs.push_back(int32_t(conn.size()));
            conn.push_back(o0+a); conn.push_back(o1+a1); conn.push_back(o1+a);
            offs.push_back(int32_t(conn.size()));
        }
        base += int32_t(np);
    }

    // P 18: also in the LAGOON store of the run
    bool stored = false;
    if(p->P18>0)
    {
        static lagoon_particles *writer = nullptr;
        if(writer==nullptr)
        writer = new lagoon_particles("./REEF3D_NHFLOW.lagoon","NHFLOW","nhflow_humans","dem","REEF3D_NHFLOW_Human",
                                      p->plog ? "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p->plog->id()) + "}" : "",
                                      {{"velocity",3,false},{"person",1,true},{"part",1,true},{"act",1,true}},1,"polys");
        stored = writer->output(t,count,id.size(),xo.data(),{vo.data(),id.data(),part.data(),act.data()},conn,offs);
    }

    if(!(stored && p->P18==1))
    {
        char name[256];
        output_folder(outdir);
        std::snprintf(name,sizeof(name),"%s/REEF3D-Human-%08d.vtp",outdir.c_str(),count);
        std::ofstream f(name,std::ios::binary);
        const size_t N = id.size(), C = offs.size();
        size_t off = 0;
        auto arr = [&](const char *type, const char *nm, int comp, size_t bytes)
        {
            f<<"<DataArray type=\""<<type<<"\" Name=\""<<nm<<"\"";
            if(comp>1) f<<" NumberOfComponents=\""<<comp<<"\"";
            f<<" format=\"appended\" offset=\""<<off<<"\"/>\n";
            off += bytes+4;
        };
        f<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n<PolyData>\n";
        f<<"<FieldData>\n<DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">"<<std::setprecision(12)<<t<<"</DataArray>\n</FieldData>\n";
        f<<"<Piece NumberOfPoints=\""<<N<<"\" NumberOfPolys=\""<<C<<"\">\n<PointData>\n";
        arr("Float32","velocity",3,12*N); arr("Int32","person",1,4*N); arr("Int32","part",1,4*N); arr("Int32","act",1,4*N);
        f<<"</PointData>\n<Points>\n";
        arr("Float32","Points",3,12*N);
        f<<"</Points>\n<Polys>\n";
        arr("Int32","connectivity",1,4*conn.size()); arr("Int32","offsets",1,4*C);
        f<<"</Polys>\n</Piece>\n</PolyData>\n<AppendedData encoding=\"raw\">\n_";
        auto raw = [&](const void *d, size_t bytes)
        {
            const uint32_t nb = uint32_t(bytes);
            f.write(reinterpret_cast<const char*>(&nb),4);
            if(bytes>0) f.write(static_cast<const char*>(d),std::streamsize(bytes));
        };
        raw(vo.data(),12*N); raw(id.data(),4*N); raw(part.data(),4*N); raw(act.data(),4*N);
        raw(xo.data(),12*N); raw(conn.data(),4*conn.size()); raw(offs.data(),4*C);
        f<<"\n</AppendedData>\n</VTKFile>\n";
        f.close();
        if(p->plog)
        p->plog->written(p,count,"humans","dem",name,0);
    }
    ++count;
}

// -----------------------------------------------------------------------------------------------------------------
// checkpoints: the state of every person, the same on all ranks
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::ckpt_state(lexer *p, ghostcell *pgc, std::vector<double> &v)
{
    v.clear();
    if(!started) return;
    v.push_back(double(P.size()));
    for(double x : {tmap,tprint,tlog,double(count)}) v.push_back(x);
    // the map of the water as it was read last
    v.push_back(double(map.zs.size()));
    for(size_t c=0; c<map.zs.size(); ++c)
    for(double x : {map.zs[c],map.u[c],map.v[c],double(map.wet[c])}) v.push_back(x);

    for(auto &q : P)
    {
        std::vector<double> s;
        q->body.pack(s); q->motor.pack(s); q->brain.pack(s);
        for(double x : {q->under,q->undermax,q->undersum,q->reserve,q->hvmax,q->way,q->last(0),q->last(1),q->last(2),q->alive ? 1.0 : 0.0}) s.push_back(x);
        s.insert(s.end(),q->du.begin(),q->du.end());
        for(const human_body::element &E : q->body.elem)
        {
            for(int c=0; c<3; ++c) s.push_back(E.I(c));
            for(int c=0; c<3; ++c) s.push_back(E.F(c));
            s.push_back(E.slope);
        }
        MPI_Bcast(s.data(),int(s.size()),MPI_DOUBLE,q->owner,pgc->mpi_comm);
        v.push_back(double(s.size()));
        v.insert(v.end(),s.begin(),s.end());
        v.push_back(double(q->lastact)); v.push_back(double(q->lastmode));
    }
}

bool human_coupling::ckpt_restore(lexer *p, ghostcell *pgc, const std::vector<double> &v)
{
    restored = v;
    return v.empty() || std::lround(v[0])==long(P.size());
}

void human_coupling::ckpt_apply(lexer *p)
{
    if(restored.empty()) return;
    const double *b = restored.data()+1;
    tmap = *b++; tprint = *b++; tlog = *b++; count = int(std::lround(*b++));
    const size_t nm = size_t(std::llround(*b++));
    for(size_t c=0; c<nm; ++c, b+=4)
    if(nm==map.zs.size()) {map.zs[c] = b[0]; map.u[c] = b[1]; map.v[c] = b[2]; map.wet[c] = char(b[3]>0.5);}
    for(auto &q : P)
    {
        ++b;
        q->body.unpack(b); q->motor.unpack(b); q->brain.unpack(b);
        for(double *x : {&q->under,&q->undermax,&q->undersum,&q->reserve,&q->hvmax,&q->way,&q->last(0),&q->last(1),&q->last(2)}) *x = *b++;
        q->alive = *b++>0.5;
        for(double &x : q->du) x = *b++;
        for(human_body::element &E : q->body.elem)
        {
            for(int c=0; c<3; ++c) E.I(c) = *b++;
            for(int c=0; c<3; ++c) E.F(c) = *b++;
            E.slope = *b++;
        }
        q->lastact = int(std::lround(*b++)); q->lastmode = int(std::lround(*b++));
    }
    restored.clear();
}
