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

#include"sound_cfd.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include"6DOF_cfd.h"
#include"output_folder.h"
#include<cmath>
#include<cstdio>

sound_cfd *sound_cfd::inst = nullptr;

sound_cfd::sound_cfd(lexer *p, fdm*, ghostcell *pgc, sixdof *p6dof) : p6dof_(p6dof)
{
    sound_field::file F;
    F.S.rho = p->W1;
    std::string msg;

    // the free surface of the flow, flat, beyond its domain
    const bool fsf = p->F30>0 || p->F80>0;
    if(fsf && p->F60>-1.0e19)
    {
        F.S.surf = true;
        F.S.zs = p->F60;
    }

    if(!sound_field::read("sound_sources.dat",F,msg))
    {
        if(p->mpirank==0)
        cout<<"W 60: "<<msg<<endl;

        pgc->final(true);
        exit(1);
    }

    if(!F.grid)
    {
        F.S.x0 = p->global_xmin; F.S.x1 = p->global_xmax;
        F.S.y0 = p->global_ymin; F.S.y1 = p->global_ymax;
        F.S.z0 = p->global_zmin; F.S.z1 = p->global_zmax;
        F.S.dx = p->DXM;
    }
    F.S.twoD = (p->j_dir==0);
    bed_ = F.S.bed;
    kind_ = (p->X10>0) ? F.bodies : int(sound_field::BODY_NONE);

    // the box ends at the free surface
    if(F.S.surf)
    F.S.z1 = MIN(F.S.z1, F.S.z0 + F.S.dx*std::lround((F.S.zs - F.S.z0)/F.S.dx));

    if(F.ear)
    {
        flo_ = F.ear_lo;
        fhi_ = F.ear_hi;
    }

    field_ = new sound_field(pgc->mpi_comm, F.S, F.src);
    inst = this;

    for(const auto &x : F.probes)
    {
        hyd_id_.push_back(field_->add_probe(x[0],x[1],x[2]));
        hydro_.emplace_back();
        hpos_.push_back(x);
    }

    if(p->mpirank==0)
    {
        cout<<"W 60: underwater sound, "<<F.src.size()<<" source(s), "<<field_->cells()<<" cells of "<<F.S.dx<<" m, x "<<F.S.x0<<" to "<<F.S.x1;
        if(!F.S.twoD)
        cout<<", y "<<F.S.y0<<" to "<<F.S.y1;
        cout<<", z "<<F.S.z0<<" to "<<F.S.z1<<", c "<<F.S.c<<" m/s, time step "<<field_->dt_max()<<" s, up to "<<field_->f_max()<<" Hz; "
            <<(F.S.surf ? "a free surface" : "open at the top")<<(F.S.bed ? ", a sea bed" : "")<<endl;

        for(size_t n=0; n<hydro_.size(); ++n)
        {
            char s[200];
            snprintf(s,sizeof(s),"./REEF3D_CFD_Sound/REEF3D_sound_probe_%zu.dat",n+1);
            output_folder_of(s);
            out_.push_back(new std::ofstream());
            if(reefckpt_open(*out_.back(),s,p->I45))
            *out_.back()<<"# hydrophone at "<<hpos_[n][0]<<" "<<hpos_[n][1]<<" "<<hpos_[n][2]<<": t [s], p [Pa], the particle velocity vx vy vz [m/s] (nothing written while the water is quiet)"<<endl;
        }
    }
}

int sound_cfd::add_ear()
{
    ear_id_.push_back(field_->add_probe(0.0,0.0,0.0));
    ears_.emplace_back();
    return int(ears_.size()) - 1;
}

void sound_cfd::geometry(lexer *p, fdm *a, ghostcell *pgc)
{
    // the cells of the sound within the flow: air, solid, topography, from the rank that owns the point
    const sound_field::setup &S = field_->conf();
    const double h = S.dx;
    const int i0 = MAX(0, int(std::ceil((p->global_xmin - S.x0)/h - 0.5))), i1 = int(std::floor((MIN(p->global_xmax,S.x1) - S.x0)/h - 0.5));
    const int j0 = S.twoD ? 0 : MAX(0, int(std::ceil((p->global_ymin - S.y0)/h - 0.5))), j1 = S.twoD ? 0 : int(std::floor((MIN(p->global_ymax,S.y1) - S.y0)/h - 0.5));
    const int k0 = MAX(0, int(std::ceil((p->global_zmin - S.z0)/h - 0.5))), k1 = int(std::floor((MIN(p->global_zmax,S.z1) - S.z0)/h - 0.5));

    if(i1<i0 || j1<j0 || k1<k0)
    return;

    const bool fsf = p->F30>0 || p->F80>0;
    if(!fsf && p->solidread==0 && p->toporead==0)
    return;

    const int ni = i1 - i0 + 1, nj = j1 - j0 + 1, nk = k1 - k0 + 1;
    std::vector<int> m(size_t(ni)*nj*nk, -1);

    for(int kk=0; kk<nk; ++kk)
    {
        const double z = S.z0 + (k0 + kk + 0.5)*h;
        if(z<p->originz || z>=p->endz)
        continue;
        for(int jj=0; jj<nj; ++jj)
        {
            const double y = S.twoD ? 0.5*(p->global_ymin + p->global_ymax) : S.y0 + (j0 + jj + 0.5)*h;
            if(p->j_dir==1 && (y<p->originy || y>=p->endy))
            continue;
            for(int ii=0; ii<ni; ++ii)
            {
                const double x = S.x0 + (i0 + ii + 0.5)*h;
                if(x<p->originx || x>=p->endx)
                continue;
                int c = sound_field::WATER;
                if(p->toporead>0 && p->ccipol4a(a->topo,x,y,z)<0.0)
                c = bed_ ? sound_field::BED : sound_field::RIGID;
                else if(p->solidread>0 && p->ccipol4a(a->solid,x,y,z)<0.0)
                c = sound_field::RIGID;
                else if(fsf && p->ccipol4(a->phi,x,y,z)<0.0)
                c = sound_field::AIR;
                m[size_t(ii) + size_t(ni)*(size_t(jj) + size_t(nj)*size_t(kk))] = c;
            }
        }
    }

    MPI_Allreduce(MPI_IN_PLACE,m.data(),int(m.size()),MPI_INT,MPI_MAX,pgc->mpi_comm);

    field_->set_cells([&](double x, double y, double z, int now)
    {
        const int i = int(std::lround((x - S.x0)/h - 0.5)) - i0, j = S.twoD ? 0 : int(std::lround((y - S.y0)/h - 0.5)) - j0;
        const int k = int(std::lround((z - S.z0)/h - 0.5)) - k0;
        if(i<0 || i>=ni || j<0 || j>=nj || k<0 || k>=nk)
        return now;
        const int c = m[size_t(i) + size_t(ni)*(size_t(j) + size_t(nj)*size_t(k))];
        // a pile or a sea bed of sound_sources.dat stays
        if(c<0 || (c==sound_field::WATER && (now==sound_field::RIGID || now==sound_field::BED)))
        return now;
        return c;
    });
}

void sound_cfd::bodies(lexer *p)
{
    // the floating bodies without the fish: triangles, place and velocity (the same on every rank)
    sixdof_cfd *q = dynamic_cast<sixdof_cfd*>(p6dof_);
    if(q==nullptr)
    return;

    std::vector<sound_field::body> B;
    for(int n=0; n<q->objects(); ++n)
    {
        sixdof_obj_cfd *o = q->object(n);
        if(o->deform_on() || o->amr_tricount()<1)
        continue;

        B.emplace_back();
        sound_field::body &b = B.back();
        for(int d=0; d<3; ++d)
        {
            b.c[d] = o->amr_c(d);
            b.v[d] = o->amr_u(d);
            b.w[d] = o->amr_u(3+d);
        }
        double **x[3] = {o->amr_tri(0), o->amr_tri(1), o->amr_tri(2)};
        b.tri.reserve(9*size_t(o->amr_tricount()));
        for(int t=0; t<o->amr_tricount(); ++t)
        for(int e=0; e<3; ++e)
        for(int d=0; d<3; ++d)
        b.tri.push_back(x[d][t][e]);
    }
    if(B.empty())
    return;

    field_->set_bodies(B,kind_);

    if(!told_)
    {
        const double V = field_->body_volume();
        if(p->mpirank==0)
        cout<<"W 60: "<<B.size()<<" floating "<<(B.size()==1 ? "body" : "bodies")<<" in the sound, "
            <<(kind_==sound_field::BODY_SOFT ? "soft (full of air)" : (kind_==sound_field::BODY_MOVING ? "rigid, its motion is heard" : "rigid"))
            <<", "<<V<<(field_->conf().twoD ? " m2" : " m3")<<" on its grid"<<endl;
        told_ = true;
    }
}

void sound_cfd::step(lexer *p, fdm *a, ghostcell *pgc)
{
    const double t0 = p->simtime, t1 = p->simtime + p->dt;

    if(kind_==sound_field::BODY_MOVING || (kind_!=sound_field::BODY_NONE && !field_->quiet(t0,t1)))
    bodies(p);

    if(!field_->quiet(t0,t1) && (!sounding_ || t0>=tgeo_ + 0.1))
    {
        geometry(p,a,pgc);
        tgeo_ = t0;
    }

    const int n = field_->advance(t0,t1);
    nsteps_ += n;

    for(size_t q=0; q<ears_.size(); ++q)
    ears_[q].hear(field_->trace(ear_id_[q]));

    for(size_t q=0; q<hydro_.size(); ++q)
    {
        hydro_[q].hear(field_->trace(hyd_id_[q]));
        if(p->mpirank==0)
        {
            char s[160];
            for(const sound_field::sample &u : field_->trace(hyd_id_[q]))
            {
                snprintf(s,sizeof(s),"%.7f %.6g %.6g %.6g %.6g\n",u.t,u.p,u.v[0],u.v[1],u.v[2]);
                *out_[q]<<s;
            }
        }
    }

    // the end of a sound
    if(sounding_ && n==0)
    {
        levels(p);
        if(p->mpirank==0)
        cout<<"W 60: the water is quiet again at "<<t0<<" s, "<<nsteps_<<" steps of the sound so far"<<endl;
    }
    sounding_ = (n>0);
}

void sound_cfd::levels(lexer *p)
{
    if(p->mpirank!=0 || (hydro_.empty() && ears_.empty()))
    return;

    output_folder("./REEF3D_CFD_Sound");
    std::ofstream f("./REEF3D_CFD_Sound/REEF3D_sound_probes.dat");
    f<<"# the levels of the hydrophones and of the ears of the bodies until t = "<<p->simtime<<" s: the peak pressure [dB re 1 uPa], the sound"
     <<" exposure level [dB re 1 uPa^2 s], the largest particle acceleration below 20 Hz and in 20-380 Hz [m/s^2] (hydrophones)"<<endl;
    auto db = [](double x, double m) {return x>0.0 ? m*std::log10(x) + 120.0 : 0.0;};
    for(size_t n=0; n<hydro_.size(); ++n)
    {
        sound_ear e = hydro_[n];
        const sound_ear::heard h = e.take();
        f<<"probe "<<n+1<<" \t "<<hpos_[n][0]<<" \t "<<hpos_[n][1]<<" \t "<<hpos_[n][2]<<" \t "<<db(e.peak,20.0)<<" \t "<<db(e.exposure,10.0)<<" \t "<<h.lo<<" \t "<<h.hi<<endl;
    }
    for(size_t n=0; n<ears_.size(); ++n)
    f<<"ear "<<n<<" \t "<<db(ears_[n].peak,20.0)<<" \t "<<db(ears_[n].exposure,10.0)<<endl;
}

void sound_cfd::finish(lexer *p)
{
    levels(p);
    if(nsteps_>0)
    {
        char s[200];
        snprintf(s,sizeof(s),"./REEF3D_CFD_Sound/REEF3D_sound_map_%05i.dat",p->mpirank+1);
        output_folder_of(s);
        field_->write_map(s,1);
    }
    for(std::ofstream *f : out_)
    f->flush();
}

void sound_cfd::ckpt_write(reefckpt &ck) const
{
    std::vector<double> v, e;
    field_->state(v);
    ck.rank_blob("sound",v);

    for(double x : {double(ears_.size()), double(hydro_.size()), sounding_ ? 1.0 : 0.0, tgeo_, double(nsteps_)})
    e.push_back(x);
    for(const sound_ear &q : ears_) q.state(e);
    for(const sound_ear &q : hydro_) q.state(e);
    ck.blob("sound_ears",e);
    for(std::ofstream *f : out_)
    f->flush();
}

void sound_cfd::ckpt_read(lexer *p, reefckpt &ck)
{
    if(!ck.has("sound_ears"))
    return;
    const std::vector<double> e = ck.get_blob("sound_ears");
    size_t k = 5;
    if(e.size()>=5 && size_t(e[0])==ears_.size() && size_t(e[1])==hydro_.size())
    {
        sounding_ = (e[2]!=0.0);
        tgeo_ = e[3];
        nsteps_ = int(e[4]);
        for(sound_ear &q : ears_) q.restore(e,k);
        for(sound_ear &q : hydro_) q.restore(e,k);
    }

    // the sound in the water: on the same ranks only (else it starts quiet)
    int ok = (ck.same_decomposition() && field_->restore(ck.get_rank_blob("sound",p->mpirank))) ? 1 : 0;
    if(ok==0 && p->mpirank==0 && sounding_)
    cout<<"W 60: a restart on other ranks within a sound: the water starts quiet"<<endl;
}
