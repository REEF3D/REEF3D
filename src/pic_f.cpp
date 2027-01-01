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

#include"pic_f.h"
#include"reefckpt.h"
#include"pic_gfm.h"
#include"cfd_device.h"
#include<utility>
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"fluid_update_fsf.h"
#include"fluid_update_fsf_heat.h"
#include"fluid_update_fsf_heat_Bouss.h"
#include"fluid_update_fsf_comp.h"
#include"fluid_update_fsf_concentration.h"
#include"fluid_update_rheology.h"
#include"fluid_update_void.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"field4.h"
#include<sys/stat.h>
#include<sys/types.h>
#include<iostream>
#include<string>

namespace
{
double lapt[pic_lap::N] = {};
double lap0 = 0.0;
int lapnow = -1;
long lapn = 0;

void lap_change(int part)
{
    const double t = cfd_device_clock::now();
    if(lapnow>=0)
    lapt[lapnow] += t-lap0;
    lap0 = t;
    lapnow = part;
}
}

pic_lap::pic_lap(int part) : before(lapnow)
{
    if(cfd_device_clock::on())
    lap_change(part);
}

pic_lap::~pic_lap()
{
    if(cfd_device_clock::on())
    lap_change(before);
}

void pic_lap::reset()
{
    std::fill(lapt,lapt+N,0.0);
}

void pic_lap::step(lexer *p, ghostcell *pgc, size_t np)
{
    if(!cfd_device_clock::on())
    return;

    ++lapn;

    if(p->P12<=0 || p->count%p->P12!=0)
    return;

    static const char *name[N] = {"order", "particles to faces", "velocity into the air", "columns", "faces to particles", "move",
                                  "redistribution", "water fraction", "surface", "reinitialisation", "density", "volume solve", "volume shift", "rest"};
    double mean[N], most[N], sum = 0.0;

    for(int m=0; m<N; ++m)
    {
    lapt[m] /= double(lapn);
    mean[m] = pgc->globalsum(lapt[m])/double(p->M10);
    most[m] = pgc->globalmax(lapt[m]);
    sum += mean[m];
    lapt[m] = 0.0;
    }
    lapn = 0;

    const double all = pgc->globalsum(double(np)), big = pgc->globalmax(double(np));

    if(p->mpirank!=0)
    return;

    cout<<"PIC time: per step "<<sum<<" s, "<<(long long)all<<" particles, at most "<<(long long)big<<" on a rank; mean over the ranks (largest):";
    for(int m=0; m<N; ++m)
    cout<<(m>0 ? " + " : " ")<<name[m]<<" "<<mean[m]<<" ("<<most[m]<<")";
    cout<<endl;
}

pic_f::pic_f(lexer *p, fdm *a, ghostcell *pgc, reini *ppreini, ioflow *ppflow, heat *pheat, concentration *pconc, poisson *pppois, solver *ppsolv)
{
    static_assert(sizeof(pic_data)==NF*sizeof(double),"pic_data must be plain doubles");

    // the subdomain and the domain
    xloc_s = p->XN[0+marge];
    xloc_e = p->XN[p->knox+marge];
    yloc_s = p->YN[0+marge];
    yloc_e = p->YN[p->knoy+marge];
    zloc_s = p->ZN[0+marge];
    zloc_e = p->ZN[p->knoz+marge];

    xglo_s = pgc->globalmin(xloc_s);
    xglo_e = pgc->globalmax(xloc_e);
    yglo_s = pgc->globalmin(yloc_s);
    yglo_e = pgc->globalmax(yloc_e);
    zglo_s = pgc->globalmin(zloc_s);
    zglo_e = pgc->globalmax(zloc_e);
    periodic_ini(p,pgc);

    fmarg = p->margin;
    grid_ini(p);
    npd = p->F83>=1 ? p->F83 : 1;
    npc = npd*npd*(p->j_dir==1 ? npd : 1);

    printtime = 0.0;
    printcount = 0;
    seeded = lost = lost_total = sent = sent_total = 0;
    added = removed = added_total = removed_total = 0;
    phitime = 0.0;

    // F 81 1, 2: the free surface and the momentum of the water from the particles, in place of
    // the level set transport; with F 81 2 the density and viscosity follow it (the fluid update of
    // the level set), F 81 1 is single phase (those of the water)
    surface = (p->F81==1 || p->F81==2);
    flipmode = (p->F81==1 || p->F81==2);
    single = (p->F81==1);
    rkstages = flipmode && p->F76==1;
    staged = false;
    redist_clock = 0.0;
    apic = flipmode && (p->F77==1 || p->F77==2);
    relaxzones = surface && p->B90>0 && (p->B98==2 || p->B99==1 || p->B99==2);
    // the particles in the ghost cells of an inflow (B 60) and of the waves at the boundary (B 98 3, 4; B 99 3, 4, 5)
    wavein = surface && p->B60==0 && p->B90>0 && (p->B98==3 || p->B98==4);
    inflowsrc = surface && (p->B60>0 || wavein);
    outflowsrc = surface && p->B90>0 && (p->B99==3 || p->B99==4 || p->B99==5);
    preini = ppreini;
    ppois = pppois;
    psolv = ppsolv;
    pflow = ppflow;
    pupdate = nullptr;
    dfull = 1.0;
    uw = uo = km1 = nullptr;
    vw = vo = km2 = nullptr;
    ww = wo = km3 = nullptr;

    gcval_phi = 51;
    if(p->F50==2)
    gcval_phi = 52;
    if(p->F50==3)
    gcval_phi = 53;
    if(p->F50==4)
    gcval_phi = 54;

    if(surface)
    {
        if(p->F30>0 && p->H10==0 && p->W30==0 && p->F300==0 && p->W90==0)
        pupdate = new fluid_update_fsf(p,a,pgc);

        if(p->F30>0 && p->H10==0 && p->W30==1 && p->F300==0 && p->W90==0)
        pupdate = new fluid_update_fsf_comp(p,a,pgc);

        if(p->F30>0 && p->H10>0 && p->W90==0 && p->F300==0 && p->H3==1)
        pupdate = new fluid_update_fsf_heat(p,a,pgc,pheat);

        if(p->F30>0 && p->H10>0 && p->W90==0 && p->F300==0 && p->H3==2)
        pupdate = new fluid_update_fsf_heat_Bouss(p,a,pgc,pheat);

        if(p->F30>0 && p->C10>0 && p->W90==0 && p->F300==0)
        pupdate = new fluid_update_fsf_concentration(p,a,pgc,pconc);

        if(p->F30>0 && p->H10==0 && p->W30==0 && p->F300==0 && p->W90>0)
        pupdate = new fluid_update_rheology(p);

        if(pupdate==nullptr)
        pupdate = new fluid_update_void();

        uw = new field1(p);
        vw = new field2(p);
        ww = new field3(p);
        km1 = new field1(p);
        km2 = new field2(p);
        km3 = new field3(p);

    }

    if(flipmode)
    {
        uo = new field1(p);
        vo = new field2(p);
        wo = new field3(p);
    }

    if(single && p->F41==2)
    pocket_ini(p);

    if(p->mpirank==0)
    {
    mkdir("./REEF3D_CFD_PIC",0777);

    if(reefckpt_open(logout,"./REEF3D_CFD_PIC/REEF3D-CFD-PIC-Log.dat",p->I45))
    logout<<"t \t particles \t left_domain \t sent_between_ranks \t added \t removed \t phi_time"<<endl;

    if(flipmode)
    cout<<"PIC (F 81 "<<p->F81<<"): the free surface and the momentum of the water from the particles"<<(single ? ", single phase, " : ", the air Eulerian, ")<<"("
        <<(p->F77==1 ? std::string("APIC") : (p->F77==2 ? "FLIP "+std::to_string(p->F82)+" with the affine velocities" : "FLIP "+std::to_string(p->F82)))<<"), "<<npc<<" per cell"<<endl;
    else if(surface)
    cout<<"PIC (F 81 "<<p->F81<<"): the free surface from the particles, "<<npc<<" per cell"<<endl;
    else
    cout<<"PIC (F 81 "<<p->F81<<"): passive particles, "<<npc<<" per cell"<<endl;
    }
}

pic_f::~pic_f()
{
    dev_free();

    if(ppa!=nullptr)
    pic_gfm_air_field(nullptr,ppa);

    delete plab;
    delete wsolid;
    if(!pid_shared)
    delete ppid;
    delete ppa;

    if(logout.is_open())
    logout.close();
}

void pic_f::ini(lexer *p, fdm *a, ghostcell *pgc)
{
    solids(p,a);
    solid_exact(p,a,pgc);
    seed(p,a,pgc);

    waves_ini(p);

    // B 60: the particles of the inflow in its ghost cells; the waves at the boundary
    if(inflowsrc && !wavein)
    inflow_seed(p,a,pgc);

    if(wavein || outflowsrc)
    wave_rows(p,a,pgc);

    // the free surface of the start from the particles
    if(surface)
    {
    phi_ini(p,a,pgc);
    phi_build(p,a,pgc);
    water_velocity(p,a,pgc);
    }

    if(relaxzones || wavein)
    water_balance(p,a,pgc);

    for(auto &q : P)
    {
    velocity(p,a,q.x,q.y,q.z,q.u,q.v,q.w);
    if(apic)
    affine(p,q,locate(p,q.x,q.y,q.z));
    }

    // the first output (on a restart, I 45 1: the particles come from the checkpoint, which was printed)
    if(p->I45!=1)
    print(p,pgc);

    pic_lap::reset();
}

// the positions at the start of the step and those now
void pic_f::swap_xn()
{
    dev_stale();

    for(auto &q : P)
    {
    std::swap(q.x,q.xn[0]);
    std::swap(q.y,q.xn[1]);
    std::swap(q.z,q.xn[2]);
    }
}

void pic_f::start(lexer *p, fdm *a, ghostcell *pgc)
{
    {
    pic_lap lap(pic_lap::REST);

    // F 81 1, 2: the particles move with the velocity of the water
    if(surface)
    water_velocity(p,a,pgc);

    // F 81 1: the horizontal momentum of the columns at the free surface
    column_momentum(p,a,pgc);

    // F 81 1, 2: the particles take the velocity (APIC) or its change (FLIP) of the water, at
    // their position at the start of the step: the momentum step gives the velocity of the water
    // that was at the faces then (no convection on the grid)
    if(flipmode && staged)
    {
        swap_xn();
        g2p(p,a);
        swap_xn();
    }
    else
    if(flipmode)
    g2p(p,a);

    // F 76 1: they moved in the stages of the step already (pic_f::stage)
    if(!staged)
    {
    move(p,a,pgc);
    xchange(p,pgc);
    }
    staged = false;

    // F 78: the redistribution against the rows and gaps of the particles, every F 78 steps at
    // CFL 0.25. With the adaptive time step (dt in proportion to N 47) every F 78 0.25/N 47 steps:
    // the same interval in time whatever N 47. Every 30 steps at CFL 0.08 the sloshing tank lost
    // 1.51 % (F 81 1) and 0.73 % (F 81 2) of its energy per period, every 94 steps 1.23 % and 0.51 %
    // (at CFL 0.25 1.11 % and 0.54 %)
    if(surface && p->F78>0)
    {
        redist_clock += p->N48>0 ? p->N47/0.25 : 1.0;

        if(redist_clock >= double(p->F78) - 1.0e-9)
        {
        redistribute(p,a,pgc);
        redist_clock -= double(p->F78);
        }
    }

    if(surface)
    {
    phi_build(p,a,pgc,false,single && p->N40==5);

    // the relaxation zones: the columns of the particles to the relaxed surface (pic_f_relax.cpp)
    if(relaxzones)
    zone_stretch(p,a);

    // the particles in the water of the relaxation zones (F 86)
    if(relaxzones && p->F86>0 && p->count%p->F86==0)
    reseed(p,a,pgc,true);

    if(inflowsrc && !wavein)
    inflow_seed(p,a,pgc);

    if(wavein || outflowsrc)
    wave_rows(p,a,pgc);

    // F 81 1, 2: the particles moved apart where they are too dense, together where too thin (pic_f_volume.cpp)
    volume_correct(p,a,pgc);

    // N 40 5: the surface of the corrected particles. The projection of the next step took the surface before
    // the correction, which was ahead of the particles by a part of their last step: the pressure of a surface
    // ahead of the velocities takes energy from the waves (sloshing tank: 2.8 % of the energy per period,
    // 0.7 % with the surface built again). With N 40 3 the stages build it
    if(p->N40==5)
    {
    deepkeep = true;
    phi_build(p,a,pgc);
    deepkeep = false;
    }

    // the waves in a closed flume (B 98 2, 3, 4): its water stays the same (pic_f_relax.cpp)
    if(relaxzones || wavein)
    water_balance(p,a,pgc);
    }

    if(print_due(p))
    print(p,pgc);
    }

    if(cfd_device_clock::on())
    {
    ++dev_steps;
    if(p->P12>0 && p->count%p->P12==0)
    {
    dev_time(p,dev_steps);
    dev_steps = 0;
    }
    }

    pic_lap::step(p,pgc,P.size());
}
