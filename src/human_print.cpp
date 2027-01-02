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
    if(!C.empty()) cars_events(p);
    if(P.empty()) return;
    ps.assign(NL*P.size(),0.0);

    for(size_t n=0; n<P.size(); ++n)
    {
        person &q = *P[n];
        if(q.owner!=p->mpirank) continue;
        const human_body &b = q.body;
        double *s = &ps[NL*n];
        const double v[NL] = {b.com(0),b.com(1),b.com(2),b.vcom(0),b.vcom(1),b.vcom(2),b.heading()*180.0/PI,double(q.motor.mode()),
                              double(!q.alive ? int(human_brain::GONE) : (q.exit.inside() ? (q.exit.stage==human_exit::SEATED ? int(human_brain::INSIDE) : int(human_brain::LEAVING)) : q.brain.act())),q.brain.depth(),q.brain.current()(0),q.brain.current()(1),
                              b.Fw(0),b.Fw(1),b.Fw(2),b.Fb(2),b.footload[0],b.footload[1],b.bodyload,q.motor.margin,q.motor.lean,
                              b.power,q.under,q.reserve,double(q.motor.falls()),double(q.motor.steps()),q.way,q.undermax,q.undersum,q.hvmax,
                              b.workpos,q.brain.tstart()<1.0e19 ? q.brain.tstart() : -1.0,q.alive ? 1.0 : 0.0,double(q.hit)};
        std::copy(v,v+NL,s);
    }
    MPI_Allreduce(MPI_IN_PLACE,ps.data(),int(ps.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    for(size_t n=0; n<P.size(); ++n) P[n]->alive = ps[NL*n+32]>0.5;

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
        for(size_t e=0; e+1<note.size(); e+=2) if(note[e]==std::to_string(n)) write(note[e+1].c_str());
        const int hit = int(std::lround(s[33]));
        if(hit>0 && hit!=q.lasthit) {write(("hit_by_" + C[hit-1]->name).c_str()); q.lasthit = hit;}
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
    if(!C.empty()) cars_log(p);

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
// the skin: one for men, women and children each, coarser where there are many persons
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::skin_ini()
{
    const double detail = P.size()<=4 ? 1.0 : (P.size()<=24 ? 1.6 : 2.4);
    skin.resize(3);
    p0.assign(1,0);
    for(const auto &q : P)
    {
        q->type = q->body.H<1.42 ? human_skin::CHILD : (q->female ? human_skin::WOMAN : human_skin::MAN);
        if(!skin[q->type]) skin[q->type] = std::make_unique<human_skin>(q->type,detail);
        p0.push_back(p0.back()+skin[q->type]->pt.size());
    }
}

void human_coupling::print_surface(lexer *p, ghostcell *pgc)
{
    const double t = p->simtime + p->dt;
    if(dtprint<=0.0 || t<tprint-1.0e-10) return;
    tprint = t + dtprint - std::fmod(t,dtprint)*0.0;
    if(!C.empty() && p->mpirank==0) cars_surface(p,t);
    if(P.empty()) {++count; return;}
    if(p0.empty()) skin_ini();

    std::vector<float> xyz(3*p0.back(),0.0f), vel(3*p0.back(),0.0f);
    for(size_t n=0; n<P.size(); ++n)
    if(P[n]->owner==p->mpirank)
    skin[P[n]->type]->pose(P[n]->body,&xyz[3*p0[n]],&vel[3*p0[n]]);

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
        const human_skin &S = *skin[P[n]->type];
        xo.insert(xo.end(),xg.begin()+3*p0[n],xg.begin()+3*p0[n+1]);
        vo.insert(vo.end(),vg.begin()+3*p0[n],vg.begin()+3*p0[n+1]);
        for(const human_skin::point &q : S.pt)
        {
            id.push_back(int32_t(n+1));
            part.push_back(int32_t(q.part));
            act.push_back(int32_t(std::lround(ps[NL*n+8])));
        }
        for(const auto &q : S.tri)
        {
            for(int c=0; c<3; ++c) conn.push_back(base+q[c]);
            offs.push_back(int32_t(conn.size()));
        }
        base += int32_t(S.pt.size());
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
        std::snprintf(name,sizeof(name),"%s/REEF3D-Human-%08d.vtp",outdir.c_str(),count);
        vtp(name,t,id.size(),xo.data(),{{"velocity",3,vo.data(),nullptr},{"person",1,nullptr,id.data()},{"part",1,nullptr,part.data()},{"act",1,nullptr,act.data()}},conn,offs);
        if(p->plog)
        p->plog->written(p,count,"humans","dem",name,0);
    }
    ++count;
}

void human_coupling::vtp(const std::string &name, double t, size_t N, const float *x, const std::vector<field> &F, const std::vector<int32_t> &conn, const std::vector<int32_t> &offs) const
{
    output_folder(outdir);
    std::ofstream f(name.c_str(),std::ios::binary);
    const size_t C = offs.size();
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
    for(const field &q : F) arr(q.f ? "Float32" : "Int32",q.name.c_str(),q.comp,4*q.comp*N);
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
    for(const field &q : F) raw(q.f ? static_cast<const void*>(q.f) : static_cast<const void*>(q.i),4*q.comp*N);
    raw(x,12*N); raw(conn.data(),4*conn.size()); raw(offs.data(),4*C);
    f<<"\n</AppendedData>\n</VTKFile>\n";
}

// -----------------------------------------------------------------------------------------------------------------
// checkpoints: the state of every person, the same on all ranks
// -----------------------------------------------------------------------------------------------------------------
// (the first number: how many persons, and which layout their state has; raised with every change of a pack())
static const double ckpt_layout = 28.0e6;

void human_coupling::ckpt_state(lexer *p, ghostcell *pgc, std::vector<double> &v)
{
    v.clear();
    if(!started) return;
    v.push_back(ckpt_layout+double(P.size()));
    for(double x : {tmap,tprint,tlog,double(count)}) v.push_back(x);
    // the map of the water as it was read last
    v.push_back(double(map.zs.size()));
    for(size_t c=0; c<map.zs.size(); ++c)
    for(double x : {map.zs[c],map.u[c],map.v[c],double(map.wet[c])}) v.push_back(x);

    for(auto &q : P)
    {
        std::vector<double> s;
        q->exit.pack(s);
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
        v.push_back(double(q->lastact)); v.push_back(double(q->lastmode)); v.push_back(double(q->lasthit));
    }
    if(!C.empty()) cars_pack(pgc,v);
}

bool human_coupling::ckpt_restore(lexer *p, ghostcell *pgc, const std::vector<double> &v)
{
    restored = v;
    return v.empty() || std::llround(v[0]-ckpt_layout)==(long long)(P.size());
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
        q->exit.unpack(b);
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
        q->lastact = int(std::lround(*b++)); q->lastmode = int(std::lround(*b++)); q->lasthit = int(std::lround(*b++));
    }
    if(!C.empty()) cars_unpack(b,p->mpirank==0);
    for(auto &q : P) if(q->exit.tout>=0.0) q->brain.go(q->exit.tout);
    restored.clear();
}
