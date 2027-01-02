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

#include"cfd_device.h"
#include"momentum_forcing.h"
#include<algorithm>
#include"6DOF.h"
#include"idiff2_FS_device.h"
#include"solid_forcing_cells.h"
#include"momentum_sink.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"turbulence.h"
#include"fsi_interface.h"
#include"coral/reef3d/coral_rodtree_link.h"
#include"coral/reef3d/coral_fem_link.h"
#include"dem.h"
#include"sediment.h"
#include"6DOF_void.h"
#include"6DOF_cfd.h"
#include"6DOF_obj_cfd.h"
#include"6DOF_prof.h"
#include"cfd_share.h"
#include"host_threads.h"
#include"cfd_rowloop.h"
#include"porosity_row.h"
#include"dem_void.h"

momentum_forcing::momentum_forcing(lexer* p) : prodtree(nullptr), pfem(nullptr)
{
    gcval_u=10;
	gcval_v=11;
	gcval_w=12;
}

momentum_forcing::~momentum_forcing()
{
    delete prodtree;
    delete pfem;
}

// no body, mooring, net or fish (momentum_sink), no structure, rod tree or FEM solid, no DEM and no particle sediment
// (body: but one floating body)
static bool forcing_no_bodies(lexer *p, sixdof *p6dof, dem *pdem, bool sed, bool body=false)
{
    static const bool on = [](){const char *e=getenv("REEF3D_FORCING_QUIET"); return !(e!=nullptr && e[0]=='0');}();

    return on && (body || dynamic_cast<sixdof_void*>(p6dof)!=nullptr) && p->X310==0 && p->X320==0 && p->X340==0
        && p->Z10==0 && p->Z20==0 && p->Z30==0 && !momentum_sink::any()
        && (pdem==nullptr || dynamic_cast<dem_void*>(pdem)!=nullptr) && !sed;
}

bool momentum_forcing::quiet(lexer *p, fdm *a, ghostcell *pgc, sixdof *p6dof, fsi*)
{
    return forcing_no_bodies(p,p6dof,pdem,psed!=nullptr || amr_psed) && pgc->solid_forcing_idle(p,a);
}

int momentum_forcing::forcing_state(lexer *p, fdm *a, ghostcell *pgc, sixdof *p6dof, fsi*)
{
    if(sixdof_cfd *pb = dynamic_cast<sixdof_cfd*>(p6dof))
    return (pb->boxed(p,a) && forcing_no_bodies(p,p6dof,pdem,psed!=nullptr || amr_psed,true)) ? BODY : FORCES;

    if(!forcing_no_bodies(p,p6dof,pdem,psed!=nullptr || amr_psed))
    return FORCES;

    // (each of the two compares the fields only where its lists are empty or not)
    if(solid_forcing_cells(p,a,scell,sweight,sgen))
    return STATIC;

    return pgc->solid_forcing_idle(p,a) ? QUIET : FORCES;
}

void momentum_forcing::momentum_forcing_start(fdm* a, lexer* p, ghostcell *pgc, sixdof* p6dof, fsi* pfsi,
                                              field &u, field &v, field &w, field &fx, field &fy, field &fz, int iter, double alpha, bool final)
{

	starttime=pgc->timer();

    // REEF3D_CFD_DEVICE_TIME=1: where the time of the forcing goes (rank 0, per step)
    static double tfo[7] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    static double tbody[2] = {0.0,0.0};
    static long nfo = 0;
    const bool tm = cfd_device_clock::on();
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](int q){if(tm){const double t=cfd_device_clock::now(); tfo[q]+=t-t0; t0=t;}};
    
        // Forcing: zero everywhere, halos included (only the interior is applied to u/v/w below,
        // the forcing modules that spread into fx/fy/fz update the halos themselves)
        host_range(long(p->imax)*p->jmax*p->kmax,[&](long q0, long q1)
        {
        std::fill(fx.V+q0, fx.V+q1, 0.0);
        std::fill(fy.V+q0, fy.V+q1, 0.0);
        std::fill(fz.V+q0, fz.V+q1, 0.0);
        });
        lap(0);
         
        // nothing forces (REEF3D_FORCING_QUIET=0: the loops as before): the forces stay 0, the
        // velocities are not touched
        const bool idle = (quiet_pre>=0) ? (quiet_pre==QUIET) : quiet(p,a,pgc,p6dof,pfsi);

        // solids and a bed that do not move, and the velocities on the device: forced there. Where the device
        // cannot, the velocities come to the host first
        bool fdev = false;

        if(quiet_pre==STATIC)
        if(idiff2_FS_device *hd = idiff2_FS_device::holding(u.V,v.V,w.V))
        {
        fdev = hd->force(p,a,scell,sweight,sgen);

        if(!fdev)
        hd->flush();
        }

        // one body that moves, in a box around its hull (no solids, no bed). The velocities on the device: the host
        // takes those its loads read, and gives the list of the forcing
        sixdof_cfd *pbox = dynamic_cast<sixdof_cfd*>(p6dof);
        if(pbox!=nullptr && !pbox->boxed(p,a))
        pbox = nullptr;

        idiff2_FS_device *hbody = nullptr;

        if(quiet_pre==BODY)
        {
            hbody = idiff2_FS_device::holding(u.V,v.V,w.V);

            if(hbody!=nullptr && !(pbox!=nullptr && hbody->device_ghosts()))
            {
            hbody->flush();
            hbody = nullptr;
            }

            if(hbody!=nullptr)
            {
            const double tl = tm ? cfd_device_clock::now() : 0.0;
            hbody->held_list(pbox->object(0)->forcing_shell(),u,v,w);
            tbody[0] += tm ? cfd_device_clock::now()-tl : 0.0;
            }
        }

        quiet_pre = -1;

        if(!idle && !fdev && pbox==nullptr)
        pgc->solid_forcing(p,a,alpha,u,v,w,fx,fy,fz);         
        lap(1);
        
        if(pbox!=nullptr)
        pbox->list_only = hbody!=nullptr;

        pgc->flags_made = nullptr;
        p6dof->start_cfd(p,a,pgc,iter,u,v,w,fx,fy,fz,final);

        if(hbody!=nullptr)
        {
            sixdof_obj_cfd *b = pbox->object(0);
            const std::vector<int> *l[3] = {&b->forcing_cells(0),&b->forcing_cells(1),&b->forcing_cells(2)};
            const std::vector<double> *wb[3] = {&b->forcing_weights(0),&b->forcing_weights(1),&b->forcing_weights(2)};
            const std::vector<double> *ub[3] = {&b->forcing_velocities(0),&b->forcing_velocities(1),&b->forcing_velocities(2)};

            const double tl = tm ? cfd_device_clock::now() : 0.0;
            fdev = hbody->force_body(p,a,l,wb,ub);
            tbody[1] += tm ? cfd_device_clock::now()-tl : 0.0;

            if(!fdev)
            {
            hbody->flush();
            hbody = nullptr;
            b->forcing_fields(p,u,v,w,fx,fy,fz,iter);
            }

            pbox->list_only = false;
        }
        
        // nets and fish: their forces on the water, for the momentum of the next stage (the patches of the mesh
        // refinement: cfd_amr::net_forces)
        if(momentum_sink::any() && p->amr_patch==0)
        momentum_sink::cfd(p,a,pgc);
        
        pfsi->forcing(p,a,pgc,alpha,u,v,w,fx,fy,fz,final);
        
        // flexible rod trees: sample, spread reaction, advance structure (final stage); with the CFD
        // mesh refinement on level 0 only (the patches: cfd_amr::rod_sample, rod_forces)
        if(p->Z20>0 && p->amr_patch==0)
        {
            if(prodtree==nullptr)
            prodtree = new coral_rodtree_link(p,pgc);
            
            prodtree->start_cfd(p,a,pgc,alpha,u,v,w,fx,fy,fz,final);
        }

        // FEM solid structures: surface direct forcing, fluid loads, advance solid (final stage)
        if(p->Z30>0)
        {
            if(pfem==nullptr)
            pfem = new coral_fem_link(p,pgc);

            pfem->start_cfd(p,a,pgc,alpha,u,v,w,fx,fy,fz,final);
        }
        lap(2);
 
        if(!idle && !fdev)
        {
        field *const vel[3] = {&u,&v,&w}, *const frc[3] = {&fx,&fy,&fz};
        double *const mx[3] = {&a->maxF,&a->maxG,&a->maxH};
        const porosity_row cpor(p);
        const double adt = alpha*p->dt;

        for(int c=0; c<3; ++c)
        {
            if(c==1 && p->j_dir==0 && p->knoy<=p->vlast)
            continue;

            const cfd_rows R(p,c);
            const long st = c==0 ? R.si : (c==1 ? R.sj : 1);
            double big = 0.0;

            R.columns([&](int, int, long q)
            {
                const int *__restrict const fl = R.flag+q;
                const double *__restrict const por = a->porosity.V+q, *__restrict const f = frc[c]->V+q;
                double *__restrict const x = vel[c]->V+q;

                #pragma omp simd reduction(max:big)
                for(int kk=0; kk<R.nk; ++kk)
                {
                const double cp = cpor(0.5*(por[kk+st]+por[kk]));
                const double v = x[kk] + adt*cp*f[kk];
                const double s = fl[kk]>0 ? fabs(alpha*cp*f[kk]) : 0.0;
                x[kk] = fl[kk]>0 ? v : x[kk];
                big = s>big ? s : big;
                }
            });

            if(p->count<10)
            *mx[c] = MAX(big,*mx[c]);

            p->fbmax = MAX(big,p->fbmax);
        }
        }

        p->fbtime+=pgc->timer()-starttime;
        lap(3);

        // DEM: resolved particle forcing and unresolved momentum source
        if(pdem!=nullptr)
        pdem->forcing_cfd(p,a,pgc,iter,alpha,u,v,w,final);
        
        // particle sediment (CPM): two-way coupling
        if(psed!=nullptr)
        psed->forcing_cfd(p,a,pgc,alpha,u,v,w);
        if(amr_psed)
        amr_psed(p,a,alpha,u,v,w);
        lap(4);
        
        
    // ghostcell update: the flags depend on the geometry only (solid, topo, fb), rebuild when it changed
    // (a body in a box: only the cells it has written since the last time)
    int bbox[6];
    const int *box = (pbox!=nullptr && cfd_body_box::changed(a->fb.V,bbox)) ? bbox : nullptr;

    const bool newflags = pgc->geometry_changed(p,a,box);
    
    if(newflags)
    {
    // (a patch of the mesh refinement whose bodies have just made them: nothing has moved since)
    if(pgc->flags_made!=a || p->Z10>0 || p->Z30>0 || pdem!=nullptr)
    {
    pgc->solid_forcing_flag_update(p,a,box);
    pgc->gcdf_update(p,a,box);
    }
    pgc->gcb_velflagio(p,a);
    }

    if(pbox!=nullptr)
    cfd_body_box::done();
    lap(5);

    // ghost cells of the forced velocities: the implicit diffusion (combine first, then solve)
    // sets the ghost cells of the stage velocities before the forcing, so the outflow/wall ghost
    // cells inside solids and the bed would keep the unforced values for the projection
    // (D 22 2 with topo: unstable at the outflow); refresh them from the forced interior
    // (forced on the device: idiff2_FS_device::force has set them there)
    // Nothing forced and the flags as before, velocities the diffusion holds on the device: it set these ghost
    // cells last, from the values that are still there
    // (new flags: the host sets them, from the velocities of the host. Those of a body do not touch the ghost cells of
    // the velocities)
    if(newflags && hbody==nullptr)
    if(idiff2_FS_device *hd = idiff2_FS_device::holding(u.V,v.V,w.V))
    if(hd->device_ghosts())
    hd->flush();

    if((!idle && !fdev) || (newflags && hbody==nullptr) || idiff2_FS_device::holding(u.V,v.V,w.V)==nullptr)
    {
    pgc->start1(p,u,gcval_u);
    pgc->start2(p,v,gcval_v);
    pgc->start3(p,w,gcval_w);
    }
    lap(6);

    if(tm && final)
    {
        ++nfo;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            const double n = double(nfo);

            cout<<"N 60 time forcing: per step zero the forces "<<tfo[0]/n<<" + solids "<<tfo[1]/n<<" + bodies and structures "<<tfo[2]/n
                <<" + velocity update "<<tfo[3]/n<<" + particles "<<tfo[4]/n<<" + flags "<<tfo[5]/n<<" + ghost cells "<<tfo[6]/n<<" s"<<endl;

            // a floating body: the parts of its time since the last line (6DOF_prof.h, whose sums start again every 100 steps)
            if(pbox!=nullptr)
            {
                static double tb[sixdof_prof::N] = {0.0};
                double d[sixdof_prof::N];

                for(int q=0; q<sixdof_prof::N; ++q)
                {
                d[q] = (sixdof_prof::t[q]-(sixdof_prof::t[q]>=tb[q] ? tb[q] : 0.0))/n;
                tb[q] = sixdof_prof::t[q];
                }

                cout<<"N 60 time body: per step inside or outside "<<d[sixdof_prof::ray_io]<<" + distances "<<d[sixdof_prof::ray_dist]
                    <<" + signs and halos "<<d[sixdof_prof::ray_rest]<<" + reinitialisation "<<d[sixdof_prof::reini]
                    <<" + forcing "<<d[sixdof_prof::forcing]<<" + loads "<<d[sixdof_prof::forces]
                    <<" + drivers "<<d[sixdof_prof::other]<<" + velocities for the loads "<<tbody[0]/n<<" + forcing on the device "<<tbody[1]/n<<" s"<<endl;

                tbody[0] = tbody[1] = 0.0;
            }

            for(int q=0; q<7; ++q)
            tfo[q] = 0.0;
            nfo = 0;
        }
    }
}


