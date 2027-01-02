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

#include"pic_f_amr.h"
#include"reefckpt.h"
#include"pic_f.h"
#include"pic_gfm.h"
#include"solid_closed.h"
#include"cell_index.h"
#include"cfd_amr.h"
#include"momentum_rk.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"reini.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"levelset_solid_extend.h"
#include<algorithm>
#include<cmath>
#include<iostream>
#include<mpi.h>

// The particles on the grids of the mesh refinement: the driver of the step and the fields.
// The particles themselves (ghosts, split, merge, from grid to grid): pic_f_amr_particles.cpp

// a patch: the domain, the settings and the objects of level 0; its own fields
pic_f::pic_f(lexer *p, pic_f *b, reini *ppreini, ioflow *ppflow)
{
    xloc_s = p->XN[0+marge];
    xloc_e = p->XN[p->knox+marge];
    yloc_s = p->YN[0+marge];
    yloc_e = p->YN[p->knoy+marge];
    zloc_s = p->ZN[0+marge];
    zloc_e = p->ZN[p->knoz+marge];

    xglo_s = b->xglo_s;
    xglo_e = b->xglo_e;
    yglo_s = b->yglo_s;
    yglo_e = b->yglo_e;
    zglo_s = b->zglo_s;
    zglo_e = b->zglo_e;

    for(int d=0; d<3; ++d)
    {
    per[d] = b->per[d];
    per_s[d] = b->per_s[d];
    per_e[d] = b->per_e[d];
    }

    fmarg = p->margin;
    grid_ini(p);
    npd = b->npd;
    inair = b->inair;
    npc = b->npc;

    printtime = 0.0;
    printcount = 0;
    seeded = lost = lost_total = sent = sent_total = 0;
    added = removed = added_total = removed_total = 0;
    phitime = 0.0;

    surface = b->surface;
    flipmode = b->flipmode;
    single = b->single;
    rkstages = b->rkstages;
    apic = b->apic;
    staged = false;
    redist_clock = 0.0;
    relaxzones = false;     // the zones stay on level 0
    inflowsrc = wavein = outflowsrc = false;     // the inflow (B 60) as well: the patches keep away from it (tables)
    amr = patch = true;

    preini = ppreini;
    pflow = ppflow;
    pupdate = nullptr;
    ppois = nullptr;
    psolv = nullptr;
    gcval_phi = b->gcval_phi;

    ctab_d = b->ctab_d;
    ctab_c = b->ctab_c;
    dfull = b->dfull;

    uw = new field1(p);
    vw = new field2(p);
    ww = new field3(p);
    km1 = new field1(p);
    km2 = new field2(p);
    km3 = new field3(p);
    uo = new field1(p);
    vo = new field2(p);
    wo = new field3(p);

    if(b->ppa!=nullptr)
    pocket_ini(p);
}

const char* pic_f_amr::why(lexer *p)
{
    if(p->F81!=1)
    return "the single phase F 81 1 (F 81 2 and F 81 10 not yet)";
    if(!(p->N40==3 && p->F76==1) && p->N40!=5)
    return "the particles in the stages of SSP-RK3 (N 40 3, F 76 1) or the one-step scheme (N 40 5)";
    if(p->F77!=1)
    return "the APIC transfer (F 77 1): its gradients split the particles at a patch edge";
    if(p->F75!=0)
    return "F 75 0";
    if(p->G7!=0)
    return "one time step for all levels (G 7 0)";
    if(p->G40!=0)
    return "the patches on the ranks of their level-0 cells (G 40 0)";
    if(pic_dem_bodies(p))
    return "no resolved DEM bodies (E 11 2, 3)";
    if(p->B90>0 && (p->B98>2 || p->B99>2))
    return "the waves by the relaxation zones (B 98 2, B 99 1, 2)";
    if(p->periodic3!=0)
    return "no periodic boundaries in z";
    return nullptr;
}

pic_f_amr::pic_f_amr(pic_f *base, reini *ppreini, ioflow *ppflow) : g0(base), preini(ppreini), pflow(ppflow)
{
}

pic_f_amr::~pic_f_amr()
{
    for(auto &q : gp)
    delete q.second;
    delete g0;
}

pic_f& pic_f_amr::F(int g)
{
    return g<0 ? *g0 : *gp.at(pamr->P[g]);
}

// f(pic_f, lexer, fdm, grid) for every grid of this rank, the patches with their fdm in the ghostcell
template<class T>
void pic_f_amr::each(T &&f)
{
    for(int l=0; l<=pamr->maxlev; ++l)
    level(l,f);
}

template<class T>
void pic_f_amr::level(int l, T &&f)
{
    if(l==0)
    {
        f(*g0,p0,a0,-1);
        return;
    }

    for(int id : pamr->lev[l])
    {
        cfd_amr_patch *c = pamr->CP(id);
        cfd_amr_scope ps(pgc0,c->a,a0);
        f(F(id),c->pp,c->a,id);
    }
}

// the boundary values of a velocity component of grid g
void pic_f_amr::bc(int g, field &f, int c)
{
    lexer *p = pamr->glex(g);

    if(c==0)
    pgc0->start1(p,f,10);
    if(c==1)
    pgc0->start2(p,f,11);
    if(c==2)
    pgc0->start3(p,f,12);
}

void pic_f_amr::ini(lexer *p, fdm *a, ghostcell *pgc)
{
    p0 = p;
    a0 = a;
    pgc0 = pgc;

    // level 0 alone: the patches are made afterwards (driver::cfd_driver, refinement)
    g0->ini(p,a,pgc);
}

// the patches are there (cfd_amr::ini): the particles onto them
void pic_f_amr::refinement(lexer*, fdm*, ghostcell*, cfd_amr *pc)
{
    pamr = pc;
    pamr->pic = this;
    g0->pocket_share(pamr->ppid0);
    g0->amr = true;

    dim = 0;
    for(int d=0; d<3; ++d)
    if(pamr->rr[d]==2)
    ++dim;

    // the ids of new particles: beyond those of the seeding and the reseeding
    idnext = 4.5e15 + double(p0->mpirank);
    idstep = p0->mpi_size;

    for(auto &q : g0->P)
    {
    q.xn[0] = q.x;
    q.xn[1] = q.y;
    q.xn[2] = q.z;
    }

    sync_grids();
    still_level();
    rehome(true);

    // the seeding on level 0 does not see a solid thinner than its cells (the legs of a jacket): its particles there
    // lie inside the solid of the finer grid. They cannot move, take part in the free surface and in the velocities
    // next to the solid, and in a wave trough they counted as drops: left out
    long long nin = 0;
    each([&nin](pic_f &f, lexer *p, fdm *a, int g)
    {
        if(g<0 || !f.insolid)
        return;

        const size_t n = f.P.size();
        double d, nn[3];

        f.P.erase(std::remove_if(f.P.begin(),f.P.end(),[&](const pic_data &q)
        {
            return f.solid_distance(p,a,q.x,q.y,q.z,d,nn) && d<-0.1*p->DXM;
        }),f.P.end());

        nin += (long long)(n-f.P.size());
    });

    ghosts(false);
    phi(false);
    water();

    long long n[3] = {(long long)g0->P.size(), 0, nin};
    for(auto &q : gp)
    n[1] += (long long)q.second->P.size();
    MPI_Allreduce(MPI_IN_PLACE,n,3,MPI_LONG_LONG,MPI_SUM,pgc0->mpi_comm);

    if(p0->mpirank==0)
    {
    std::cout<<"PIC with mesh refinement: "<<n[0]<<" particles on level 0, "<<n[1]<<" on the patches"<<std::endl;

        if(n[2]>0)
        std::cout<<"PIC with mesh refinement: "<<n[2]<<" particles inside the solids of the finer grids left out"<<std::endl;
    }
}

void pic_f_amr::drop(r3patch *c)
{
    const auto it = gp.find(c);

    if(it==gp.end())
    return;

    pool.insert(pool.end(),it->second->P.begin(),it->second->P.end());
    delete it->second;
    gp.erase(it);
}

void pic_f_amr::sync_grids()
{
    for(int id=0; id<pamr->npat; ++id)
    {
        r3patch *c = pamr->P[id];

        if(gp.count(c)>0)
        continue;

        cfd_amr_patch *cp = pamr->CP(id);
        cfd_amr_scope ps(pgc0,cp->a,a0);

        pic_f *q = new pic_f(cp->pp,g0,cp->preini,cp->pflow);
        q->pocket_share(cp->ppid);
        q->solids(cp->pp,cp->a);
        q->support(cp->pp,cp->a);
        gp[c] = q;
    }

    tables();
}

// ---------------------------------------------------------------------------------------------
// the step
// ---------------------------------------------------------------------------------------------

// F 41 2: as pic_f::pockets, the closed air pockets over the leaf cells of all grids (cfd_amr::pocket_grids)
void pic_f_amr::pockets(lexer*, fdm*, ghostcell*)
{
    if(pamr==nullptr || g0->ppa==nullptr)
    return;

    const std::function<field&(int,int)> pf = [this](int g, int k) -> field&
    {
        pic_f &f = F(g);
        return k==0 ? *f.plab : (k==1 ? *f.ppid : *f.ppa);
    };
    pamr->pocket_grids(p0,pgc0,pf);

    each([](pic_f &f, lexer *p, fdm*, int) { f.pocket_marks(p); });

    for(int L=0; L<2; ++L)
    {
        pamr->pocket_layer(pf,[this]() { each([](pic_f &f, lexer *p, fdm*, int) { f.pocket_layer(p); }); });
        pamr->pocket_fill(pgc0,[this](int g) -> field& { return *F(g).ppa; });
        pamr->pocket_fill(pgc0,[this](int g) -> field& { return *F(g).plab; });
    }
}

// as pic_f::step_begin on all grids
void pic_f_amr::step_begin(lexer*, fdm*, ghostcell*)
{
    if(pamr==nullptr)
    return;

    each([](pic_f &f, lexer *p, fdm *a, int)
    {
        f.solids(p,a);
        f.order(p);
    });

    ghosts(true);

    const vfield u = [this](int g, int c) -> field&
    {
        fdm *a = pamr->gfd(g);
        return c==0 ? static_cast<field&>(a->u) : (c==1 ? static_cast<field&>(a->v) : static_cast<field&>(a->w));
    };
    const vfield uw = [this](int g, int c) -> field& { return F(g).ext(c); };

    for(int c=0; c<3; ++c)
    if(c!=1 || p0->j_dir==1)
    each([&](pic_f &f, lexer *p, fdm *a, int) { f.p2g(p,a,c,f.gh); });

    sync(u,false);

    each([&](pic_f &f, lexer *p, fdm*, int g)
    {
        const int size = p->imax*p->jmax*p->kmax;

        for(int c=0; c<3; ++c)
        if(c!=1 || p0->j_dir==1)
        {
            const double *V = u(g,c).V;

            for(int n=0; n<size; ++n)
            f.conv[c][n] = V[n] - f.conv[c][n];
        }
    });

    velocity(u,uw,true);

    // at the patch edges (within 2 cells) half of the difference of the velocities of the particles to the extended
    // ones: with all of it, it grew there from step to step (still water: 0.09 m/s after 4 s, 1e-4 m/s with half)
    each([&](pic_f &f, lexer *p, fdm *a, int g)
    {
        const gtable &T = tab[g+1];

        for(int c=0; c<3; ++c)
        if(c!=1 || p0->j_dir==1)
        {
            f.excess_begin(p,a,c);

            for(int i=0; i<p->knox; ++i)
            for(int j=0; j<p->knoy; ++j)
            for(int k=0; k<p->knoz; ++k)
            if(T.rim[f.lid(p,i,j,k)])
            {
                double &x = f.excess[c][cell_index(p,i,j,k)];
                x *= 0.5;
                f.ext(c).V[cell_index(p,i,j,k)] -= x;
            }
        }
    });

    sync(uw,true);

    for(int l=0; l<=pamr->maxlev; ++l)
    wall_velocity(l);

    each([&](pic_f &f, lexer *p, fdm*, int)
    {
        const int size = p->imax*p->jmax*p->kmax;

        for(int c=0; c<3; ++c)
        std::copy(f.ext(c).V,f.ext(c).V+size,f.old(c).V);
    });
}

void pic_f_amr::stage_convection(lexer *p, int c, double w, field &f)
{
    if(p==p0)
    {
    g0->stage_convection(p,c,w,f);
    return;
    }

    for(int id=0; id<pamr->npat; ++id)
    if(pamr->P[id]->pp==p)
    {
    F(id).stage_convection(p,c,w,f);
    return;
    }
}

void pic_f_amr::stage(int s)
{
    // the input velocity of the stage before
    velocity([this,s](int g, int c) -> field& { return pamr->gmom(g)->amr_vel(pamr->gfd(g),c,s-1); },
             [this](int g, int c) -> field& { return F(g).ext(c); },true);

    each([&](pic_f &f, lexer *p, fdm *a, int) { f.stage_move(p,a,s); });

    if(s<3)
    {
    ghosts(false);
    phi(true);
    return;
    }

    count_lost();
    rehome(false);
}

// the particles that left the domain, of all grids and ranks
void pic_f_amr::count_lost()
{
    double lost = 0.0;
    each([&](pic_f &f, lexer*, fdm*, int) { lost += double(f.lost); });

    g0->lost = (long long)pgc0->globalsum(lost);
    g0->lost_total += g0->lost;
}

void pic_f_amr::air(int s)
{
    pamr->restrict_vel(s);

    const vfield v = [this,s](int g, int c) -> field& { return pamr->gmom(g)->amr_velout(pamr->gfd(g),c,s); };
    velocity(v,v,false);
}

// pic_f::water_velocity on all grids
void pic_f_amr::water()
{
    velocity([this](int g, int c) -> field&
             {
                 fdm *q = pamr->gfd(g);
                 return c==0 ? static_cast<field&>(q->u) : (c==1 ? static_cast<field&>(q->v) : static_cast<field&>(q->w));
             },
             [this](int g, int c) -> field& { return F(g).ext(c); },true);
}

// as pic_f::start on all grids; then the regrid of the refinement, which cfd_amr::step leaves to the particles
void pic_f_amr::start(lexer *p, fdm *a, ghostcell *pgc)
{
    water();

    column_momentum();

    // the velocities at the positions of the start of the step (N 40 5: the particles are still there)
    const bool onestep = p->N40==5;

    g0->air_ini(p,pgc);

    each([&](pic_f &f, lexer *q, fdm *fa, int)
    {
        if(f.inair)
        f.tear(q,fa,*g0->wind,g0->dtvelocity>0.0 ? g0->dtvelocity : p->dt);
        if(!onestep)
        f.swap_xn();
        f.g2p(q,fa);
        if(!onestep)
        f.swap_xn();
    });

    // the drag of the air on the drops of all grids (pic_air)
    if(g0->inair)
    {
        std::vector<pic_f*> all;
        each([&all](pic_f &f, lexer*, fdm*, int) { all.push_back(&f); });
        g0->air_drag(p,pgc,all);
    }

    // N 40 5: the particles move with the projected velocity (pic_f::start); xn: where they took it (ghosts)
    if(onestep)
    {
        each([](pic_f &f, lexer *q, fdm *fa, int)
        {
            for(auto &t : f.P)
            {
            t.xn[0] = t.x;
            t.xn[1] = t.y;
            t.xn[2] = t.z;
            }

            f.move_all(q,fa);
        });
        count_lost();
        rehome(false);
    }

    if(p->F78>0)
    {
        g0->redist_clock += p->N48>0 ? p->N47/0.25 : 1.0;

        if(g0->redist_clock >= double(p->F78) - 1.0e-9)
        {
        merge();
        redistribute();
        g0->redist_clock -= double(p->F78);
        }
    }

    ghosts(false);
    phi(false);

    if(g0->relaxzones)
    {
        g0->zone_stretch(p,a);

        if(p->F86>0 && p->count%p->F86==0)
        g0->reseed(p,a,pgc,true);
    }

    // B 60: the new particles of the inflow, on level 0 (pic_f::start)
    if(g0->inflowsrc)
    g0->inflow_seed(p,a,pgc);

    // the reservoir behind an open end at a fixed level, on level 0 as well
    if(g0->outflowsrc)
    g0->wave_rows(p,a,pgc);

    volume();

    // N 40 5: the surface of the corrected particles (pic_f::start)
    if(onestep)
    {
        ghosts(false);
        phi(false);
    }

    // the waves in a closed flume (B 98 2): its water stays the same
    if(g0->relaxzones)
    {
        double behind = 0.0;

        if(g0->crest_x<1.0e29)
        for(int g=0; g<pamr->npat; ++g)
        behind += F(g).water_behind(g0->crest_x);

        g0->water_balance(p,a,pgc,behind);
    }

    log();

    if(g0->print_due(p))
    {
        // all particles through level 0
        const size_t n = g0->P.size();

        for(auto &q : gp)
        g0->P.insert(g0->P.end(),q.second->P.begin(),q.second->P.end());

        g0->print(p,pgc);
        g0->P.resize(n);
    }

    if(pamr->pic_regrid(p,pgc))
    {
        sync_grids();
        rehome(true);
        ghosts(false);
        phi(false);

        // the velocity of the water on the new patches, whose gradients the next pic_f_amr::ghosts takes
        each([](pic_f &f, lexer*, fdm*, int)
        {
            for(int c=0; c<3; ++c)
            {
            f.carried[c].clear();
            f.excess[c].clear();
            }
        });
        water();
    }
}

// particles on level 0 and on the patches, splits and merges, and over all particles the water, its centre of
// mass, momentum, kinetic and potential energy (z from the bottom of the domain, per density)
void pic_f_amr::log()
{
    if(p0->P12<=0 || p0->count%p0->P12!=0)
    return;

    double s[11] = {0,0,0,0,0,0,0,0,0,0,0};
    s[2] = double(nsplit);
    s[3] = double(nmerge);

    for(int g=-1; g<pamr->npat; ++g)
    {
        const pic_f &f = F(g);
        s[g<0 ? 0 : 1] += double(f.P.size());

        for(const auto &q : f.P)
        {
            const double z = q.z-g0->zglo_s;
            s[4] += q.vol;
            s[5] += q.vol*q.x;
            s[6] += q.vol*z;
            s[7] += q.vol*q.u;
            s[8] += q.vol*q.w;
            s[9] += 0.5*q.vol*(q.u*q.u + q.v*q.v + q.w*q.w);
            s[10] += std::fabs(p0->W22)*q.vol*z;
        }
    }

    MPI_Allreduce(MPI_IN_PLACE,s,11,MPI_DOUBLE,MPI_SUM,pgc0->mpi_comm);

    if(p0->mpirank!=0)
    return;

    if(!logout.is_open())
    {
    if(reefckpt_open(logout,"./REEF3D_CFD_PIC/REEF3D-CFD-PIC-AMR-Log.dat",p0->I45))
    logout<<"t \t level_0 \t patches \t splits \t merges \t water \t x \t z \t momentum_x \t momentum_z \t kinetic \t potential"<<std::endl;
    logout.precision(12);
    }

    logout<<p0->simtime<<" \t "<<s[0]<<" \t "<<s[1]<<" \t "<<s[2]<<" \t "<<s[3]<<" \t "<<s[4]<<" \t "<<s[5]/s[4]<<" \t "<<s[6]/s[4]
          <<" \t "<<s[7]<<" \t "<<s[8]<<" \t "<<s[9]<<" \t "<<s[10]<<std::endl;
}

// ---------------------------------------------------------------------------------------------
// the fields
// ---------------------------------------------------------------------------------------------

// the faces around the patches of level l from their siblings
void pic_f_amr::siblings(int l, const vfield &v)
{
    if(sib[l]==0)
    return;

    std::vector<cfd_amr::fspec> fs;

    for(int c=0; c<3; ++c)
    if(c!=1 || p0->j_dir==1)
    fs.push_back({c,2,[&v,c](int g) -> field& { return v(g,c); }});

    pamr->fill(l,fs,true);
}

// the faces of the coarser levels under the patches from the finer ones, then those around the patches from
// the coarser level and the boundary values; wall: the velocity along the walls of the domain into the
// ghost faces (pic_f::wall_ghost)
void pic_f_amr::sync(const vfield &v, bool wall)
{
    std::vector<std::function<field&(int)>> none, faces;

    for(int c=0; c<3; ++c)
    faces.push_back([&v,c](int g) -> field& { return v(g,c); });

    for(int l=pamr->maxlev; l>=1; --l)
    {
        pamr->restrict_level(l,none,faces);

        if(l>=2)
        siblings(l-1,v);
    }

    std::vector<cfd_amr::fspec> fs;

    for(int c=0; c<3; ++c)
    if(c!=1 || p0->j_dir==1)
    fs.push_back({c,1,[&v,c](int g) -> field& { return v(g,c); }});

    for(int l=0; l<=pamr->maxlev; ++l)
    {
        if(l>0)
        pamr->fill(l,fs);

        level(l,[&](pic_f &f, lexer *p, fdm *a, int g)
        {
            for(int c=0; c<3; ++c)
            if(c!=1 || p0->j_dir==1)
            bc(g,v(g,c),c);

            if(wall)
            {
            f.wall_ghost(p);
            f.inflow_ghost(p,a);
            }
        });
    }
}

// pic_f::extend (the single phase) for the three components on all grids, level by level: the faces around
// the patches of a level from the coarser level, extended there before, and between the layers from the
// siblings. walls: dst are the velocities uw, vw, ww for the particles, with the walls (pic_f::wall_velocity)
void pic_f_amr::velocity(const vfield &src, const vfield &dst, bool walls)
{
    std::vector<cfd_amr::fspec> fs(1), fb(2);

    for(int l=0; l<=pamr->maxlev; ++l)
    {
        for(int c=0; c<3; ++c)
        {
            if(c==1 && p0->j_dir==0)
            {
                level(l,[&](pic_f&, lexer *p, fdm*, int g)
                {
                    std::fill(dst(g,c).V,dst(g,c).V+p->imax*p->jmax*p->kmax,0.0);
                });
                continue;
            }

            level(l,[&](pic_f &f, lexer *p, fdm *a, int g) { f.ext_known(p,a,src(g,c),dst(g,c),c,true,walls); });

            fs[0] = {c,1,[&dst,c](int g) -> field& { return dst(g,c); }};
            fb[0] = {c,2,[&dst,c](int g) -> field& { return dst(g,c); }};
            fb[1] = {c,2,[this,c](int g) -> field& { return F(g).marks(c); }};

            // the marks of the known faces around the grids, from the neighbours
            auto marks = [&](bool set)
            {
                level(l,[&](pic_f &f, lexer *p, fdm*, int)
                {
                    double *M = f.marks(c).V;
                    const int j0 = p->j_dir==1 ? -f.fmarg : 0, j1 = p->j_dir==1 ? p->knoy+f.fmarg : 1;

                    for(int i=-f.fmarg; i<p->knox+f.fmarg; ++i)
                    for(int j=j0; j<j1; ++j)
                    for(int n=cell_index(p,i,j,-f.fmarg), e=n+p->knoz+2*f.fmarg; n<e; ++n)
                    if(set)
                    M[n] = f.kn1[n] ? 1.0 : 0.0;
                    else
                    f.kn1[n] = M[n]>0.5 ? 1 : 0;
                });
            };

            auto neighbours = [&]()
            {
                marks(true);

                if(l==0)
                {
                pgc0->gcparax(p0,g0->marks(c),c+1);

                if(p0->periodic1==1)
                pgc0->gc_periodic(p0,g0->marks(c),c+1,1);
                if(p0->periodic2==1 && p0->j_dir==1)
                pgc0->gc_periodic(p0,g0->marks(c),c+1,2);
                }

                level(l,[&](pic_f&, lexer*, fdm*, int g) { bc(g,dst(g,c),c); });

                if(sib[l]!=0)
                pamr->fill(l,fb,true);

                marks(false);
            };

            if(l>0)
            {
                pamr->fill(l,fs);
                neighbours();
            }

            for(int L=0; L<3; ++L)
            {
                level(l,[&](pic_f &f, lexer *p, fdm*, int g) { f.ext_layer(p,dst(g,c),c,L,true); });
                neighbours();
            }

            level(l,[&](pic_f &f, lexer *p, fdm *a, int g)
            {
                f.ext_carried(p,a,dst(g,c),c,walls);
                f.ext_rest(p,dst(g,c),c);
                bc(g,dst(g,c),c);
            });

            if(sib[l]!=0)
            {
                std::vector<cfd_amr::fspec> f1(1,fb[0]);
                pamr->fill(l,f1,true);
            }
        }

        if(walls)
        wall_velocity(l);
    }

    sync(dst,walls);
}

// pic_f::wall_velocity on the grids of level l (the velocities uw, vw, ww)
void pic_f_amr::wall_velocity(int l)
{
    level(l,[&](pic_f &f, lexer *p, fdm *a, int g)
    {
        f.wall_ghost(p);
        f.inflow_ghost(p,a);

        if(!solid_walls(p))
        return;

        std::vector<std::pair<int,double>> val[3];
        f.wall_values(p,a,val);

        for(int c=0; c<3; ++c)
        {
            if(c==1 && p->j_dir==0)
            continue;

            for(const auto &q : val[c])
            f.ext(c).V[q.first] = q.second;

            bc(g,f.ext(c),c);
        }
    });

    if(l>0 && solid_walls(p0))
    siblings(l,[this](int g, int c) -> field& { return F(g).ext(c); });

    level(l,[&](pic_f &f, lexer *p, fdm *a, int)
    {
        f.wall_ghost(p);
        f.inflow_ghost(p,a);
    });
}

void pic_f_amr::restrict_phi()
{
    std::vector<std::function<field&(int)>> none, cells(1,[this](int g) -> field& { return pamr->gfd(g)->phi; });

    for(int l=pamr->maxlev; l>=1; --l)
    pamr->restrict_level(l,cells,none);
}

// pic_f::phi_build on all grids; before: ghosts(false)
void pic_f_amr::phi(bool stage)
{
    const double t0 = pgc0->timer();

    each([this](pic_f &f, lexer *p, fdm *a, int) { f.phi_band(p,a,pgc0); });

    // the cells under the patches from the finer grid; in the band where the mean is
    restrict_phi();

    each([this](pic_f &f, lexer *p, fdm *a, int g)
    {
        const gtable &T = tab[g+1];

        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        for(int k=0; k<p->knoz; ++k)
        {
            const int l = f.lid(p,i,j,k);

            if(T.cov[l])
            f.sband[l] = std::fabs(a->phi(i,j,k)) < 0.5*f.crad[l]*f.dfull ? 1 : 0;
        }
    });

    g0->phi_rest(p0,a0,pgc0,stage);

    const int gcv = g0->gcval_phi;
    std::vector<cfd_amr::fspec> fs(1);
    fs[0] = {cfd_amr::CELL,0,[this](int g) -> field& { return pamr->gfd(g)->phi; }};

    for(int l=1; l<=pamr->maxlev; ++l)
    {
        auto around = [&]()
        {
            pamr->fill(l,fs);
            level(l,[&](pic_f&, lexer *p, fdm *a, int) { pgc0->start4(p,a->phi,gcv); });
        };

        around();
        level(l,[&](pic_f &f, lexer *p, fdm *a, int) { f.redistance(p,a,f.sband); });
        around();

        level(l,[&](pic_f &f, lexer *p, fdm *a, int)
        {
            levelset_solid_extend(p,a,pgc0,a->phi,gcv);
            f.phi_water(p,a);
        });

        for(int it=0; it<p0->F44; ++it)
        {
            if(it>0)
            around();

            level(l,[&](pic_f &f, lexer *p, fdm *a, int)
            {
                p->reini_iter = 1;

                // at the start as in all steps after it, phi is that of the particles and redistance: reini_RK3 initialises
                // a level set there, with 2 L/dx iterations on every patch (19 m with cells of 10 mm: no end in sight
                // after 20 minutes)
                const int count = p->count;
                p->count = std::max(count,1);
                f.preini->start(a,p,a->phi,pgc0,f.pflow);
                p->count = count;
            });
        }

        around();
    }

    restrict_phi();
    pgc0->start4(p0,a0->phi,gcv);
    pamr->fill_all(fs);

    g0->phitime += pgc0->timer() - t0;
}

// pic_f::column_momentum over the leaf faces of all grids. The columns are those of the faces of level 0; a face of
// a finer grid between two of them counts for both by its distance, and takes the velocity of both the same way
void pic_f_amr::column_momentum()
{
    const vfield uw = [this](int g, int c) -> field& { return F(g).ext(c); };
    const int nx = p0->gknox, ny = p0->gknoy;

    for(int c=0; c<2; ++c)
    {
        if(c==1 && p0->j_dir==0)
        continue;

        const size_t nc = size_t(nx)*ny;
        const int N = pic_f::NCOL;
        std::vector<double> loc(N*nc,0.0), col(N*nc,0.0);

        // the columns (the faces at the high side of the level-0 cells) of face (i,j) of grid g: two and their weights
        auto columns = [&](int g, int i, int j, long *q, double *w)
        {
            int o[3], I[3] = {i,j,0};
            pamr->goff(g,o);
            const int lv = pamr->glevel(g);
            int J[2][2];

            for(int d=0; d<2; ++d)
            {
                const int R = pamr->ratio(lv,d);
                const int X = I[d]+o[d];

                if(d!=c)
                {
                J[0][d] = J[1][d] = X/R;
                continue;
                }

                // position in level-0 cells: (X+1)/R - 1 the index of the face
                const int m = (X+1)%R;
                J[0][d] = (X+1)/R - 1;
                J[1][d] = J[0][d] + 1;
                w[1] = double(m)/double(R);
                w[0] = 1.0 - w[1];
            }

            // across a periodic side
            for(int m=0; m<2; ++m)
            {
                if(g0->per[0])
                J[m][0] = (J[m][0]+nx)%nx;
                if(g0->per[1])
                J[m][1] = (J[m][1]+ny)%ny;
            }

            for(int m=0; m<2; ++m)
            q[m] = (w[m]>0.0 && J[m][0]>=0 && J[m][0]<nx && J[m][1]>=0 && J[m][1]<ny) ? N*(long(J[m][0])*ny + J[m][1]) : -1;
        };

        for(int i=0; i<p0->knox; ++i)
        for(int j=0; j<p0->knoy; ++j)
        if(g0->inzone(p0,p0->XP[i+marge],p0->YP[j+marge]) || (!g0->per[0] && i+p0->origin_i+(c==0)>=nx) || (!g0->per[1] && j+p0->origin_j+(c==1)>=ny))
        loc[N*(size_t(i+p0->origin_i)*ny + (j+p0->origin_j))+2] = 1.0;

        each([&](pic_f &f, lexer *p, fdm *a, int g)
        {
            const gtable &T = tab[g+1];
            const int di = c==0, dj = c==1;

            f.column_sum(p,a,c,[&](int i, int j, int k, double d, double m, double mw, bool out)
            {
                // the leaf faces: neither cell under a finer patch, not the level-0 face at a patch edge; the
                // face at the low edge of a patch once
                const int i1 = i+di, j1 = j+dj;

                if(i>=0 && j>=0 && T.cov[f.lid(p,i,j,k)])
                return;

                if(i1<p->knox && j1<p->knoy)
                {
                if(T.cov[f.lid(p,i1,j1,k)])
                return;
                }
                else
                {
                int o[3], I[3] = {i1,j1,k};
                pamr->goff(g,o);
                int J[3];
                for(int e=0; e<3; ++e)
                I[e] += o[e];
                if(pamr->wrap(pamr->glevel(g),I,J) && pamr->covered(pamr->glevel(g),J))
                return;
                }

                if((i<0 || j<0) && pamr->CP(g)->mkind[cell_index(p,i,j,k)]!=1)
                return;

                long q[2];
                double w[2];
                columns(g,i,j,q,w);

                for(int e=0; e<2; ++e)
                if(q[e]>=0)
                {
                    if(out)
                    loc[q[e]+2] = 1.0;

                    loc[q[e]] += w[e]*d;
                    loc[q[e]+1] += w[e]*mw;
                    loc[q[e]+3] += w[e]*m;
                }
            });
        });

        MPI_Allreduce(loc.data(),col.data(),int(N*nc),MPI_DOUBLE,MPI_SUM,pgc0->mpi_comm);

        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        col[N*(size_t(i)*ny+j)+4] = (pamr->gx[0][i+1+marge]-pamr->gx[0][i+marge])*(pamr->gx[2][1+marge]-pamr->gx[2][marge])
                                  *(p0->j_dir==1 ? pamr->gx[1][j+1+marge]-pamr->gx[1][j+marge] : 1.0);

        std::vector<double> dc;
        pic_f::column_share(col,dc,nx,ny,c,0.2*std::fabs(p0->W22)*p0->dt,g0->per[0],g0->per[1]);

        each([&](pic_f &f, lexer *p, fdm *a, int g)
        {
            const int *flag = c==0 ? p->flag1 : p->flag2;
            field &e = f.ext(c);

            for(int i=0; i<p->knox; ++i)
            for(int j=0; j<p->knoy; ++j)
            {
                long q[2];
                double w[2];
                columns(g,i,j,q,w);

                const double d = (q[0]>=0 ? w[0]*dc[q[0]/N] : 0.0) + (q[1]>=0 ? w[1]*dc[q[1]/N] : 0.0);

                if(d!=0.0)
                for(int k=0; k<p->knoz; ++k)
                if(flag[cell_index(p,i,j,k)]>0)
                e.V[cell_index(p,i,j,k)] += d*f.column_weight(p,a,i,j,k,c==0,c==1);
            }
        });
    }

    sync(uw,true);
}

void pic_f_amr::redistribute()
{
    each([](pic_f &f, lexer *p, fdm *a, int) { f.redist_begin(p,a); });

    for(int it=0; it<4; ++it)
    {
        ghosts(false);
        each([](pic_f &f, lexer *p, fdm *a, int) { f.redist_iter(p,a,f.gh); });
    }

    each([](pic_f &f, lexer *p, fdm*, int) { f.redist_end(p); });

    rehome(false);
}

// pic_f::volume_correct on all grids: div d = r - 1 with the composite projection
void pic_f_amr::volume()
{
    // the columns of the relaxation zones moved, particles were added there
    if(g0->relaxzones)
    rehome(false);

    ghosts(false);

    const int ng = pamr->npat+1;
    std::vector<std::vector<double>> r(ng), save[4];

    for(int m=0; m<4; ++m)
    save[m].resize(ng);

    // the solve in the velocities and the pressure of the last stage: kept
    each([&](pic_f &f, lexer *p, fdm *a, int g)
    {
        f.volume_density(p,a,pgc0,r[g+1]);

        const int size = p->imax*p->jmax*p->kmax;
        double *V[4] = {a->u.V,a->v.V,a->w.V,a->press.V};

        for(int m=0; m<4; ++m)
        save[m][g+1].assign(V[m],V[m]+size);

        for(int m=0; m<3; ++m)
        std::fill(V[m],V[m]+size,0.0);
    });

    const std::function<void()> src = [&]()
    {
        each([&](pic_f &f, lexer *p, fdm *a, int g) { f.volume_source(p,a,r[g+1]); });
    };

    const int last = pamr->mom0->amr_stages() - 1;    // the last stage: its velocities are a->u, v, w
    const double N44 = p0->N44, res = p0->final_res;
    const int iter = p0->solveriter, piter = p0->poissoniter;
    p0->N44 = std::max(N44,1.0e-3);
    pamr->pr_project(p0,pgc0,last,&src);
    p0->N44 = N44;
    p0->solveriter = iter;
    p0->poissoniter = piter;
    p0->final_res = res;

    // u = - alpha dt grad q / rho: the displacement
    const double f1 = 1.0/(pamr->mom0->amr_alpha(last)*p0->dt);

    each([&](pic_f &f, lexer *p, fdm *a, int g)
    {
        const int size = p->imax*p->jmax*p->kmax;
        double *V[4] = {a->u.V,a->v.V,a->w.V,a->press.V};

        for(int c=0; c<3; ++c)
        {
            for(int n=0; n<size; ++n)
            f.old(c).V[n] = f1*V[c][n];

            std::fill(f.carried[c].begin(),f.carried[c].end(),0);
        }

        for(int m=0; m<4; ++m)
        std::copy(save[m][g+1].begin(),save[m][g+1].end(),V[m]);
    });

    const vfield d = [this](int g, int c) -> field& { return F(g).old(c); };
    velocity(d,d,false);

    each([](pic_f &f, lexer *p, fdm *a, int) { f.volume_move(p,a); });

    rehome(false);
}
