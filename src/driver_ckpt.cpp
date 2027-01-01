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
Author: Hans Bihs
--------------------------------------------------------------------*/

//  Checkpoints on any decomposition (P 48, I 45) and the rebalance (G 46) of FNPF, NHFLOW and CFD: the
//  state of the modules (the run part: reefrun_ckpt.h).  The arrays of the model (fnpf_ckpt_fields.h,
//  nhflow_ckpt_fields.h, the momentum and turbulence objects; for CFD every field of the run through
//  the registry ckpt_registry.h), the patches of the mesh refinement and the counters of the outputs.
//  On the same decomposition the restart continues bitwise; on another one the ghost cells come from
//  the neighbours' interiors and the domain boundaries of the writing run.
//  The 6DOF bodies of CFD and NHFLOW: their state as a blob (6DOF_obj_ckpt.cpp), their arrays on the grid
//  with those of the model; the resolved bodies of FNPF the same way (fnpf_6DOF_ckpt.cpp), their grids
//  on the patches of the mesh refinement with the patches.  REEF3D::CORAL (Z 40): its state as a blob
//  (coral_reef3d::ckpt_state), set into the model after its set-up (coral_ini).
//  The nets (X 320) are in the blob of their body; without a floating body (X 10 0) the fixed nets and
//  mooring lines are the blob of sixdof_void.  The membranes (X 330): a blob, and with the walls of coral.txt
//  their fields on the grid (ckpt_walls).  The hull as a sharp thin body or with cut faces (X 15 8, X 15 10): in
//  ckpt_walls, on the patches in nhflow_amr_ckpt.cpp; the body in the projection (X 15 11) and the open faces of the
//  fixed solids: nhflow_bodyflux::ckpt_fields.  DEM (E 10): its scalars, the particles of every rank.
//  Sediment (S 10): its slices and fields with those of the grid (the registry, ckpt_registry.h; NHFLOW
//  under the tag "reg"), its scalars, those of the rank (CPM: the parcels), the sediment cell flags; the
//  sediment of the patches and blocks of the NHFLOW mesh refinement with them (nhflow_amr_ckpt.cpp).
//  NHFLOW long-run statistics (P 160): the record and the sums of its grids (nhflow_longrun::ckpt_write).
//  Not there yet (refused with a message): 6DOF wavemaker objects; FEM structures, SEASTATE; NHFLOW with
//  Lagrangian particles; CFD with FSI.

#include"driver.h"
#include"lexer.h"
#include"ghostcell.h"
#include"fdm_fnpf.h"
#include"fdm.h"
#include"printer.h"
#include"fnpf_amr.h"
#include"fnpf.h"
#include"fnpf_body.h"
#include"fnpf_breaking.h"
#include"nhflow_breaking.h"
#include"fnpf_ice.h"
#include"reefckpt.h"
#include"cfd_pocket.h"
#include"reefrun_ckpt.h"
#include"fnpf_ckpt_fields.h"
#include"nhflow_ckpt_fields.h"
#include"slide2D.h"
#include"fdm_nhf.h"
#include"nhflow_amr.h"
#include"nhflow_thinbody.h"
#include"nhflow_hullbody.h"
#include"nhflow_bodyflux.h"
#include"nhflow_moving_wall.h"
#include"nhflow_turbulence.h"
#include"nhflow_momentum.h"
#include"nhflow_longrun.h"
#include"nhflow_timestep.h"
#include"ks_map.h"
#include"ioflow.h"
#include"cfd_ckpt.h"
#include"dem.h"
#include"human_coupling.h"
#include"sediment.h"
#include"cfd_amr.h"
#include"sound_cfd.h"
#include"6DOF.h"
#include"coral/reef3d/coral_reef3d.h"
#include"soil_stress.h"
#include"pic.h"

using namespace std;

// what the checkpoints do not cover yet, empty: all
string driver::ckpt_unsupported()
{
    // (SFLOW and SEASTATE: their own checks, sflow_f_ckpt.cpp and seastate_f_ckpt.cpp)
    if(p->A10!=3 && p->A10!=5 && p->A10!=6)
    return "the checkpoints of the driver are there for FNPF, NHFLOW and CFD only";
    // 6DOF: rigid bodies (free, towed; NHFLOW also the ship-wave pressure patch; FNPF the resolved
    // bodies with their grids) with all moorings, motion files, the ship load models and the power
    // take-off
    if(p->X10==4)
    return "6DOF wavemaker objects (X 10 4) are not in the checkpoints yet";
    if(p->A10==6)
    {
        if(p->Z10>0 || p->Z30>0) return "FSI and FEM structures are not in the checkpoints yet";
        if(p->A750>0) return "SEASTATE is not in the checkpoints yet";
    }
    if(p->A10==5)
    {
        if(p->L10>0) return "NHFLOW Lagrangian particles are not in the checkpoints yet";
        if(p->Z30>0) return "FEM structures are not in the checkpoints yet";
        if(p->A750>0) return "SEASTATE is not in the checkpoints yet";
    }
    return "";
}

void driver::ckpt_walls(const std::function<void(const char*,char,double*)> &field, bool restore)
{
    if(p->A10!=5 || (p->X330==0 && d->wall==nullptr && d->hullbody==nullptr))
    return;

    nhflow_thinbody::ckpt_mobilities(d,field);

    if(d->thinbody!=nullptr)
    {
        d->thinbody->ckpt_fields(p,field);
        if(restore)
        d->thinbody->ckpt_restored(p);
    }

    if(p->X330>0)
    p6dof->membrane_ckpt_fields(p,field,restore);
    if(d->wall!=nullptr)
    d->wall->ckpt_fields(p,field,restore);
    // the hull as a sharp thin body or with cut faces (X 15 8, X 15 10)
    if(d->hullbody!=nullptr)
    {
        d->hullbody->ckpt_fields(field);
        if(restore)
        d->hullbody->ckpt_restored();
    }
}

reefrun_ckpt& driver::ckpt()
{
    if(rck!=nullptr)
    return *rck;

    reefrun_ckpt::hooks h;

    h.unsupported = [this](){ return ckpt_unsupported(); };

    h.write = [this](reefckpt &ck)
    {
        auto wd = [&](const char *n, char k, double *V){ if(V==nullptr) return; if(k=='S') ck.put_S(n,V); else if(k=='F') ck.put_F(n,V); else ck.put_C(n,V); };
        auto wi = [&](const char *n, char k, int *V)   { if(V==nullptr) return; if(k=='S') ck.put_Si(n,V); else if(k=='F') ck.put_Fi(n,V); else ck.put_Ci(n,V); };

        if(p->A10==3)
        {
            // a device holds the state (N 60): the slices of the state, the potential and the 3D velocities on the
            // host first, as the CPU step leaves them
            if(c->state_fill)
            {
            c->state_fill(p,pgc,2);
            if(c->vel3D_fill)
            c->vel3D_fill(p,pgc);
            }

            fnpf_ckpt_fields(p,c,wd,wi);
            if(ppfsg->body()!=nullptr)
            ppfsg->body()->ckpt_fields(wd,wi);
            if(pfamr!=nullptr)
            pfamr->ckpt_write(ck);
            // the time scheme (A 310 5: the time level before)
            ppfsg->ckpt_pull();
            ppfsg->ckpt_fields([&](const char *n, char k, double *V){ wd(n,k,V); });
            vector<double> ts;
            ppfsg->ckpt_state(ts);
            ck.blob("fnpf_time",ts);
            // the breaking model: its slices, the crest tracking (A 350 4, 5)
            if(fnpf_breaking *b = dynamic_cast<fnpf_breaking*>(ppfsg->fsf()))
            {
                b->ckpt_fields(p,wd);
                b->wd_ckpt_fields(p,wd,wi);
                vector<double> bs;
                b->ckpt_state(bs);
                ck.rank_blob("fnpf_crests",bs);
            }
        }
        if(p->A10==5)
        {
            // a device holds the state (N 60): all fields and the state of the step on the host first
            if(pnhfstep->pdev!=nullptr)
            pnhfstep->pdev->state_host(p,d,pgc);

            nhflow_ckpt_fields(p,d,wd,wi);
            pnhfturb->ckpt_fields(wd,wi);
            pnhfmom->ckpt_fields(wd,wi);
            // the breaking model: its events, the crest tracking (A 550 4, 5)
            if(nhflow_breaking *b = pnhfmom->breaker())
            {
                b->ckpt_fields(p,d,wd);
                vector<double> bs;
                b->ckpt_state(bs);
                ck.rank_blob("nhflow_crests",bs);
            }
            if(d->slide!=nullptr)
            d->slide->ckpt_fields(wd,wi);
            wd("dem_ALPHAV",'C',pdem->ckpt_alpha());
            ckpt_walls([&](const char *n, char k, double *V){ wd(n,k,V); },false);
            // the body in the projection (X 15 11), the open faces of the fixed solids
            if(nhflow_bodyflux::active(p,d))
            {
                nhflow_bodyflux::ckpt_fields(p,d,[&](const char *n, char k, double *V){ wd(n,k,V); },[](const char*){ return false; },false);
                wi("FBNEAR",'S',d->FBNEAR);
                if(d->openship)
                wi("HNEAR",'S',d->HNEAR);
            }
            if(pnhfamr!=nullptr)
            pnhfamr->ckpt_write(ck);
            if(plongrun!=nullptr)
            plongrun->ckpt_write(p,ck,pnhfamr);
        }
        if(p->A10==6)
        {
            cfd_ckpt_write(p,ck);
            if(pcfdamr!=nullptr)
            pcfdamr->ckpt_write(ck);
        }

        // the 6DOF bodies (the same on all ranks); FNPF: the resolved bodies
        if(p->X10>0 && p->A10==3 && ppfsg->body()!=nullptr)
        {
            vector<double> sd;
            ppfsg->body()->ckpt_state(p,sd);
            ck.blob("sixdof",sd);
            vector<double> sr;
            ppfsg->body()->ckpt_rank_state(sr);
            ck.rank_blob("sixdof_rank",sr);
        }
        if(p->X10>0 && p->A10!=3)
        {
            vector<double> sd;
            p6dof->ckpt_state(p,sd);
            ck.blob("sixdof",sd);
            wd("sixdof_slice",'S',p6dof->ckpt_slice());
        }

        // the membranes (X 330)
        if(p->A10==5 && p->X330>0)
        {
            vector<double> sm;
            p6dof->membrane_ckpt_state(sm);
            ck.blob("membranes",sm);
        }
        // the hull of X 15 8, X 15 10: the loads of its last stages
        if(p->A10==5 && d->hullbody!=nullptr)
        {
            vector<double> sh;
            d->hullbody->ckpt_state(sh);
            ck.blob("hullbody",sh);
        }

        // without a floating body: the fixed nets (X 320) and mooring lines (X 310) of sixdof_void
        if(p->X10==0 && p->A10!=3 && (p->X320>0 || p->X310>0))
        {
            vector<double> sd;
            p6dof->ckpt_state(p,sd);
            ck.blob("sixdof_void",sd);
        }

        // ice floes (A 380): global, rank 0's state
        if(pfice!=nullptr)
        {
            vector<double> is;
            pfice->ckpt_state(is);
            ck.blob(p->A10==3 ? "fnpf_ice" : "ice",is);
        }

        // REEF3D::CORAL (the same on all ranks), its outputs on disk up to the checkpoint
        if(pcoral!=nullptr)
        {
            vector<double> cs;
            pcoral->ckpt_state(cs);
            ck.blob("coral",cs);
            pcoral->flush();
        }

        // sediment (S 10): NHFLOW the registry of its grid (the slices of the sediment objects; CFD has them with
        // its fields), the scalars, those of the rank (CPM: the parcels), the sediment cell flags, the depth of
        // the NHFLOW suspended load
        if(p->S10>0 && (p->A10==5 || p->A10==6))
        {
            if(p->A10==5)
            cfd_ckpt_write(p,ck,"reg");
            vector<double> sv, sr;
            psed->ckpt_state(p,sv);
            ck.blob("sediment",sv);
            psed->ckpt_rank_state(p,sr);
            ck.rank_blob("sediment_rank",sr);
            if(p->DFBED!=nullptr)
            ck.put_Si("DFBED",p->DFBED);
            if(psed->ckpt_wln()!=nullptr)
            ck.put_S("sed_WLN",psed->ckpt_wln());
            if(p->A10==5)
            psed->ckpt_beach(p,ck,true);
        }

        // DEM (E 10): the scalars, the particles of the rank
        if(p->E10>0 && (p->A10==5 || p->A10==6))
        {
            vector<double> dg, dr;
            pdem->ckpt_state(p,dg,dr);
            ck.blob("dem",dg);
            ck.rank_blob("dem_rank",dr);
        }

        // the closed air pockets (F 41 2)
        if(p->A10==6 && p->F41==2)
        {
            vector<double> po;
            cfd_pocket_ckpt_state(po);
            ck.blob("cfd_pockets",po);
        }

        // PIC (F 81): the counters, the particles of the rank
        if(p->A10==6 && p->F81>0 && ppic!=nullptr)
        {
            vector<double> pg, pr;
            ppic->ckpt_state(p,pg,pr);
            ck.blob("pic",pg);
            ck.rank_blob("pic_rank",pr);
        }

        // underwater sound (W 60)
        if(psound!=nullptr)
        psound->ckpt_write(ck);

        // soil stress model (S 200)
        if(psoil!=nullptr)
        psoil->ckpt_write(ck);

        // people in the flood (Z 50)
        if(phuman!=nullptr)
        {
            vector<double> hs;
            phuman->ckpt_state(p,pgc,hs);
            ck.blob("human",hs);
        }

        // the state of the boundary conditions (local to the rank)
        vector<double> io;
        pflow->ckpt_state(p,io);
        ck.rank_blob("ioflow",io);
    };

    h.read = [this](reefckpt &ck, string &msg)
    {
        bool ok = true;
        auto rd = [&](const char *n, char k, double *V){ if(V==nullptr || !ck.has(n)) return; ok = (k=='S' ? ck.get_S(n,V) : (k=='F' ? ck.get_F(n,V) : ck.get_C(n,V))) && ok; };
        auto ri = [&](const char *n, char k, int *V)   { if(V==nullptr || !ck.has(n)) return; ok = (k=='S' ? ck.get_Si(n,V) : (k=='F' ? ck.get_Fi(n,V) : ck.get_Ci(n,V))) && ok; };
        auto level0 = [&]()
        {
            if(p->A10==3)
            {
            fnpf_ckpt_fields(p,c,rd,ri);
            if(ppfsg->body()!=nullptr)
            ppfsg->body()->ckpt_fields(rd,ri);
            if(fnpf_breaking *b = dynamic_cast<fnpf_breaking*>(ppfsg->fsf()))
            {
                b->ckpt_fields(p,rd);
                b->wd_ckpt_fields(p,rd,ri);
            }
            ppfsg->ckpt_fields([&](const char *n, char k, double *V){ rd(n,k,V); });
            ppfsg->ckpt_restore(ck.get_blob("fnpf_time"));
            }
            if(p->A10==5)
            {
                nhflow_ckpt_fields(p,d,rd,ri);
                pnhfturb->ckpt_fields(rd,ri);
                pnhfmom->ckpt_fields(rd,ri);
                if(nhflow_breaking *b = pnhfmom->breaker())
                b->ckpt_fields(p,d,rd);
                if(d->slide!=nullptr)
                d->slide->ckpt_fields(rd,ri);
                rd("dem_ALPHAV",'C',pdem->ckpt_alpha());
            }
        };

        // NHFLOW with sediment: the registry of its grid first, the explicit lists after it
        if(p->S10>0 && p->A10==5 && !cfd_ckpt_read(p,ck,msg,"reg"))
        return false;

        level0();
        if(p->A10==5)
        pnhfmom->ckpt_restored();

        // B 58 1: the bed roughness from the map of the case, not from the checkpoint (driver_ini_nhflow): the map
        // can be changed at a restart
        if(p->A10==5 && p->B58==1 && (p->S10==0 || p->S28==2))
        {
            const ks_map &km = ks_map::get(p);
            SLICELOOP4
            d->ks(i,j) = km.at(p->XC2D[IJ],p->YC2D[IJ],p->B50);
            pgc->gcsl_start4(p,d->ks,50);
        }
        if(p->A10==6)
        {
            if(!cfd_ckpt_read(p,ck,msg))
            return false;

            // mesh refinement: the hierarchy and the patches, then level 0 once more (the regrid to the
            // layout of the checkpoint restricted its patches)
            if(pcfdamr!=nullptr)
            {
                if(!pcfdamr->ckpt_read(ck,msg))
                return false;
                if(!cfd_ckpt_read(p,ck,msg))
                return false;
            }

            // the flags of the geometry (direct forcing, wall ghost cells): rebuilt as the first step of
            // the run did (momentum_forcing, when the geometry changed)
            if(pgc->geometry_changed(p,a))
            {
            pgc->solid_forcing_flag_update(p,a);
            pgc->gcdf_update(p,a);
            pgc->gcb_velflagio(p,a);
            }
        }
        if(p->A10==3)
        ok = ck.has("eta") && ck.has("Fifsf") && ck.has("Fi") && ok;
        if(p->A10==5)
        ok = ck.has("eta") && ck.has("UH") && ck.has("P") && ok;

        // mesh refinement: the patches, then level 0 once more (the regrid to the layout of the
        // checkpoint restricted its patches)
        if(pfamr!=nullptr || pnhfamr!=nullptr)
        {
            const bool aok = (pfamr!=nullptr) ? pfamr->ckpt_read(ck,msg) : pnhfamr->ckpt_read(ck,msg);
            if(!aok)
            return false;
            level0();
        }

        // the crest tracking of the breaking models A 350 4, 5 and A 550 4, 5 (a checkpoint without it: it starts anew)
        auto crests = [&](const char *n)
        {
            return ck.same_decomposition() ? vector<vector<double>>{ck.get_rank_blob(n,p->mpirank)} : ck.get_rank_blobs(n);
        };
        if(p->A10==3)
        if(fnpf_breaking *b = dynamic_cast<fnpf_breaking*>(ppfsg->fsf()))
        b->ckpt_restore(p,crests("fnpf_crests"),ck.same_decomposition());
        if(p->A10==5 && pnhfmom->breaker()!=nullptr)
        pnhfmom->breaker()->ckpt_restore(p,crests("nhflow_crests"),ck.same_decomposition());

        // NHFLOW long-run statistics (P 160): after the patches (the blocks are grids of the record)
        if(p->A10==5 && plongrun!=nullptr && !plongrun->ckpt_read(p,d,ck,pnhfamr,msg))
        return false;

        // FNPF: the resolved bodies (after the patches: their body grids)
        if(p->X10>0 && p->A10==3 && ppfsg->body()!=nullptr)
        {
            if(!ck.has("sixdof") || !ppfsg->body()->ckpt_restore(p,pgc,ck.get_blob("sixdof")))
            {
                msg = "the 6DOF bodies of the checkpoint do not fit this run";
                return false;
            }
            if(ck.has("sixdof_rank"))
            {
                if(ck.same_decomposition())
                ppfsg->body()->ckpt_rank_restore({ck.get_rank_blob("sixdof_rank",p->mpirank)});
                else
                ppfsg->body()->ckpt_rank_restore(ck.get_rank_blobs("sixdof_rank"));
            }
        }

        // the 6DOF bodies: their state, the trimesh at the pose (the arrays on the grid are in the fields)
        if(p->X10>0 && p->A10!=3)
        {
            if(!ck.has("sixdof") || !p6dof->ckpt_restore(p,pgc,ck.get_blob("sixdof")))
            {
                msg = "the 6DOF bodies of the checkpoint do not fit this run";
                return false;
            }
            rd("sixdof_slice",'S',p6dof->ckpt_slice());
            if(p->A10==6)
            pgc->gcdf_update(p,a);

            // NHFLOW: the ghost cells of the water level at the bodies (nhflow_forcing, from DF)
            if(p->A10==5 && (p->A516==2 || p->A516==4 || p->X240==21 || p->X10==4))
            pgc->gcsldf_update(p);
        }

        // the membranes (X 330): the fabric, then its fields and those of the water at it (the walls of coral.txt: coral_ini)
        if(p->A10==5 && p->X330>0)
        {
            if(!ck.has("membranes") || !p6dof->membrane_ckpt_restore(p,ck.get_blob("membranes")))
            {
                msg = "the membranes of the checkpoint do not fit membrane.dat (X 330): number, shape, mesh, structure or mobility";
                return false;
            }
            ckpt_walls([&](const char *n, char k, double *V){ rd(n,k,V); },true);
        }
        // the body in the projection (X 15 11), the open faces of the fixed solids
        else
        if(p->A10==5 && nhflow_bodyflux::on(p,d))
        {
            nhflow_bodyflux::ckpt_fields(p,d,[&](const char *n, char k, double *V){ rd(n,k,V); },[&](const char *n){ return ck.has(n); },true);
            if(d->FBNEAR==nullptr && ck.has("FBNEAR"))
            p->Iarray(d->FBNEAR,p->imax*p->jmax);
            ri("FBNEAR",'S',d->FBNEAR);
            if(d->openship && ck.has("HNEAR"))
            ri("HNEAR",'S',d->HNEAR);
            if(d->MBX!=nullptr)
            d->MPROJ = 1;
        }
        // the hull of X 15 8, X 15 10 (a checkpoint without it: its sides and walls start again)
        else
        if(p->A10==5 && d->hullbody!=nullptr)
        {
            if(ck.has("hullbody") && d->hullbody->ckpt_restore(ck.get_blob("hullbody")))
            ckpt_walls([&](const char *n, char k, double *V){ rd(n,k,V); },true);
            else
            if(p->mpirank==0)
            cout<<"I 45: the checkpoint has no walls of the hull (X 15 "<<p->X15<<"): they start again, the first steps differ from those of the run before"<<endl;
        }

        // without a floating body: the fixed nets and mooring lines
        if(p->X10==0 && p->A10!=3 && (p->X320>0 || p->X310>0))
        if(!ck.has("sixdof_void") || !p6dof->ckpt_restore(p,pgc,ck.get_blob("sixdof_void")))
        {
            msg = "the nets (X 320) or mooring lines (X 310) of the checkpoint do not fit this run";
            return false;
        }

        // ice floes (A 380)
        const char *icen = p->A10==3 ? "fnpf_ice" : "ice";
        if(pfice!=nullptr)
        if(!ck.has(icen) || !pfice->ckpt_restore(p,ck.get_blob(icen)))
        {
            msg = "the checkpoint has no ice floe state that fits this run (A 380)";
            return false;
        }

        // REEF3D::CORAL: its state for coral_ini (the model is set up after the fluid)
        if(p->Z40>0)
        {
            if(!ck.has("coral"))
            {
                msg = "the checkpoint has no CORAL state (Z 40)";
                return false;
            }
            coral_ckpt = ck.get_blob("coral");
        }

        // sediment (S 10): after the arrays and the flags of the geometry
        if(p->S10>0 && (p->A10==5 || p->A10==6))
        {
            if(!ck.has("sediment") || !psed->ckpt_restore(p,pgc,ck.get_blob("sediment")))
            {
                msg = "the checkpoint has no sediment state that fits this run (S 10)";
                return false;
            }
            const vector<vector<double>> sr = ck.same_decomposition() ? vector<vector<double>>{ck.get_rank_blob("sediment_rank",p->mpirank)}
                                                                      : ck.get_rank_blobs("sediment_rank");
            if(!psed->ckpt_rank_restore(p,pgc,sr,ck.same_decomposition()))
            {
                msg = "the sediment state of the ranks does not fit this run (S 10)";
                return false;
            }
            if(p->DFBED!=nullptr && ck.has("DFBED"))
            ok = ck.get_Si("DFBED",p->DFBED) && ok;
            if(psed->ckpt_wln()!=nullptr && ck.has("sed_WLN"))
            ok = ck.get_S("sed_WLN",psed->ckpt_wln()) && ok;
            if(p->A10==5)
            ok = psed->ckpt_beach(p,ck,false) && ok;
        }

        // DEM (E 10): applied at its first step, after the set-up from dem.txt
        if(p->E10>0 && (p->A10==5 || p->A10==6))
        {
            const vector<vector<double>> dr = ck.same_decomposition() ? vector<vector<double>>{ck.get_rank_blob("dem_rank",p->mpirank)}
                                                                      : ck.get_rank_blobs("dem_rank");
            if(!ck.has("dem") || !pdem->ckpt_restore(p,ck.get_blob("dem"),dr,ck.same_decomposition()))
            {
                msg = "the checkpoint has no DEM state that fits this run (E 10)";
                return false;
            }
        }

        // the closed air pockets (F 41 2)
        if(p->A10==6 && p->F41==2)
        cfd_pocket_ckpt_restore(ck.get_blob("cfd_pockets"));

        // PIC (F 81): after the fields and the patches
        if(p->A10==6 && p->F81>0 && ppic!=nullptr)
        {
            if(!ck.has("pic"))
            {
                msg = "the checkpoint has no PIC particles (F 81)";
                return false;
            }
            const vector<vector<double>> pr = ck.same_decomposition() ? vector<vector<double>>{ck.get_rank_blob("pic_rank",p->mpirank)}
                                                                      : ck.get_rank_blobs("pic_rank");
            if(!ppic->ckpt_restore(p,a,pgc,ck.get_blob("pic"),pr,ck.same_decomposition()))
            {
                msg = "the PIC particles of the checkpoint do not fit this run (F 81, F 83)";
                return false;
            }
        }

        // people in the flood (Z 50): applied at their first step
        if(phuman!=nullptr)
        {
            if(!ck.has("human") || !phuman->ckpt_restore(p,pgc,ck.get_blob("human")))
            {
                msg = "the checkpoint has no persons that fit this run (Z 50, human.dat)";
                return false;
            }
        }

        // the state of the boundary conditions: on the same decomposition (else they start again)
        if(ck.same_decomposition())
        pflow->ckpt_restore(p,ck.get_rank_blob("ioflow",p->mpirank));

        // underwater sound (W 60)
        if(psound!=nullptr)
        psound->ckpt_read(p,ck);

        // soil stress model (S 200): a checkpoint without it starts the soil again
        if(psoil!=nullptr && !psoil->ckpt_read(ck) && p->mpirank==0)
        cout<<"soil: no soil state in the checkpoint, the soil starts again"<<endl;

        return ok;
    };

    h.printer_state = [this](vector<double> &v){ pprint->ckpt_state(v); };
    h.printer_restore = [this](const vector<double> &v){ pprint->ckpt_restore(v); };

    h.flush = [this]()
    {
        pprint->flush_outputs();
        if(pcoral!=nullptr)
        pcoral->flush();
        if(pfice!=nullptr)
        pfice->flush_outputs();
        if(pfamr!=nullptr)
        pfamr->flush_outputs();
        if(pnhfamr!=nullptr)
        pnhfamr->flush_outputs();
        if(pcfdamr!=nullptr)
        pcfdamr->flush_outputs();
    };

    h.loadmap = [this](lexer *pp)
    {
        if(pfamr!=nullptr)
        pfamr->write_loadmap(pp);
        if(pnhfamr!=nullptr)
        pnhfamr->write_loadmap(pp);
        if(pcfdamr!=nullptr)
        pcfdamr->write_loadmap(pp);
        // CFD with CPM (no mesh refinement): the parcels per cell (CPM_loadmap.cpp)
        if(pp->A10==6 && pcfdamr==nullptr && pp->S10>0 && psed!=nullptr)
        psed->loadmap(pp,a,pgc);
    };

    rck = new reefrun_ckpt(p,pgc,std::move(h));
    return *rck;
}

void driver::ckpt_read()
{
    ckpt().read();
}
