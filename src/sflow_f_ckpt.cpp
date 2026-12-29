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

//  SFLOW checkpoints on any decomposition (P 48, I 45) and the rebalance (G 46): the state of the
//  module for the run part (reefrun_ckpt.h).  The slices of fdm2D and the wet/dry flags
//  (sflow_ckpt_fields.h), the arrays of the momentum, turbulence, pressure, diffusion and free-surface
//  objects, the patches of the mesh refinement and the counters of the outputs.  On the same
//  decomposition the restart continues bitwise.
//  The blocks 1.. of a multi-block grid are patches of the mesh refinement (reefamr_ckpt.cpp).
//  The 6DOF bodies (one-way bodies X 10 2, ship waves X 10 3): their state as a blob, the pressure patch
//  of the ship waves as a slice.
//  Sediment (S 10): the registry of the grid, the scalars of the sediment objects; with the mesh refinement
//  and on multi-block grids those of the patches and blocks as well (sflow_amr_ckpt.cpp).
//  Not there yet (refused with a message): 6DOF wavemaker objects, SEASTATE.

#include"sflow_f.h"
#include"lexer.h"
#include"fdm2D.h"
#include"sflow_ice.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include"reefrun_ckpt.h"
#include"sflow_ckpt_fields.h"
#include"sflow_momentum.h"
#include"sflow_turbulence.h"
#include"sflow_pressure.h"
#include"sflow_diffusion.h"
#include"sflow_fsf.h"
#include"sflow_vtp_fsf.h"
#include"sflow_vtp_bed.h"
#include"sflow_amr.h"
#include"ioflow.h"
#include"6DOF.h"
#include"cfd_ckpt.h"
#include"sediment.h"
#include"hydro_sflow.h"
#include"hydro_sflow_sewer.h"
#include"hydro_sflow_ground.h"
#include"sflow_subgrid.h"
#include"sflow_structures.h"
#include"sflow_transport.h"
#include"slide2D.h"
#include"sflow_device.h"
#include"hydro_couple.h"
#include"coral/reef3d/coral_reef3d.h"

using namespace std;

string sflow_f::ckpt_unsupported(lexer *p)
{
    if(p->X10==4)
    return "6DOF wavemaker objects (X 10 4) are not in the checkpoints yet";
    if(p->A750>0)
    return "SEASTATE is not in the checkpoints yet";
    return "";
}

reefrun_ckpt& sflow_f::ckpt(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(rck!=nullptr)
    return *rck;

    reefrun_ckpt::hooks h;

    h.unsupported = [this,p](){ return ckpt_unsupported(p); };

    auto fields = [this,p,b](auto &fd, auto &fi)
    {
        sflow_ckpt_fields(p,b,fd,fi);
        pmom->ckpt_fields(fd,fi);
        pturb->ckpt_fields(fd,fi);
        ppress->ckpt_fields(fd,fi);
        pdiff->ckpt_fields(fd,fi);
        pfsf->ckpt_fields(fd,fi);
        pprint->ckpt_fields(fd,fi);     // the maxima (P 112, P 115)
        if(pamr!=nullptr)
        pamr->ckpt_fields0(fd,fi);
        // the 6DOF bodies on the grid
        if(p->X10>0)
        p6dof->ckpt_fields(fd,fi);
        // REEF3D::HYDRO: the cumulative infiltration
        if(b->hydro!=nullptr)
        b->hydro->ckpt_fields(fd,fi);
        // the slide layer (W 150)
        if(b->slide!=nullptr)
        b->slide->ckpt_fields(fd,fi);
        // subgrid bathymetry (A 237 1): the largest level of the run
        if(b->sg!=nullptr)
        fd("subgrid_emax",'S',b->sg->emax.V);
        // transport of substances (A 245 1)
        if(b->trans!=nullptr)
        b->trans->ckpt_fields(fd);
    };

    h.write = [this,p,b,pgc,fields](reefckpt &ck)
    {
        // SFLOW on a device (N 60): the fields of the host from the device, and the state of the device itself (a
        // restart on the device continues the run as it was)
        if(pdev!=nullptr)
        {
            device_pull(p,b,pgc);
            device_max(p,b,true);
            vector<double> dv;
            pdev->save(dv);
            ck.rank_blob("sflow_device",dv);
            ck.scalar("sflow_device_a270",double(p->N60));
        }

        std::function<void(const char*,char,double*)> wd = [&](const char *n, char, double *V){ if(V!=nullptr) ck.put_S(n,V); };
        std::function<void(const char*,char,int*)> wi = [&](const char *n, char, int *V){ if(V!=nullptr) ck.put_Si(n,V); };
        fields(wd,wi);
        if(pamr!=nullptr)
        pamr->ckpt_write(ck);

        // the 6DOF bodies (the same on all ranks) and the pressure patch of the ship waves
        if(p->X10>0)
        {
            vector<double> sd;
            p6dof->ckpt_state(p,sd);
            ck.blob("sixdof",sd);
            if(p6dof->ckpt_slice()!=nullptr)
            ck.put_S("sixdof_slice",p6dof->ckpt_slice());
        }

        // REEF3D::CORAL (Z 40): the state of the model, the same on all ranks
        if(pcoral!=nullptr)
        {
            vector<double> cs;
            pcoral->ckpt_state(cs);
            ck.blob("coral",cs);
            pcoral->flush();
        }

        // sediment (S 10): the registry of the grid (the slices of the sediment objects), the scalars, those
        // of the rank, the sediment cell flags
        if(p->S10>0)
        {
            cfd_ckpt_write(p,ck,"reg");
            vector<double> sv, sr;
            psed->ckpt_state(p,sv);
            ck.blob("sediment",sv);
            psed->ckpt_rank_state(p,sr);
            ck.rank_blob("sediment_rank",sr);
            if(p->DFBED!=nullptr)
            ck.put_Si("DFBED",p->DFBED);
        }

        // REEF3D::HYDRO: the volume budget (the same on all ranks)
        if(b->hydro!=nullptr)
        {
            vector<double> hv;
            b->hydro->ckpt_state(hv);
            ck.blob("hydro",hv);

            // ... the sewer network (R 120 1)
            if(b->hydro->sewer!=nullptr)
            {
                vector<double> sv;
                b->hydro->sewer->ckpt_state(pgc,sv);
                ck.blob("hydro_sewer",sv);
            }

            // ... the groundwater (R 130 1)
            if(b->hydro->ground!=nullptr)
            ck.blob("hydro_ground",b->hydro->ground->state());
        }

        // REEF3D::HYDRO coupled (R 100 2): the catchment model and the coupling (gathered on rank 0)
        if(pcpl!=nullptr)
        {
            vector<double> cv;
            pcpl->ckpt_state(p,pgc,cv);
            ck.blob("hydro_couple",cv);
        }

        // ice floes (A 380): global, rank 0's state
        if(b->ice!=nullptr)
        {
            vector<double> is;
            b->ice->ckpt_state(is);
            ck.blob("ice",is);
        }

        // hydraulic structures (A 238 1): the same on all ranks
        if(b->struc!=nullptr)
        {
            vector<double> ss;
            b->struc->ckpt_state(ss);
            ck.blob("structures",ss);
        }

        // transport of substances (A 245 1): the balance, the same on all ranks
        if(b->trans!=nullptr)
        {
            vector<double> ts;
            b->trans->ckpt_state(ts);
            ck.blob("transport",ts);
        }

        // the state of the boundary conditions (local to the rank)
        vector<double> io;
        pflow->ckpt_state(p,io);
        ck.rank_blob("ioflow",io);
    };

    h.read = [this,p,b,pgc,fields](reefckpt &ck, string &msg)
    {
        bool ok = true;
        std::function<void(const char*,char,double*)> rd = [&](const char *n, char, double *V){ if(V==nullptr || !ck.has(n)) return; ok = ck.get_S(n,V) && ok; };
        std::function<void(const char*,char,int*)> ri = [&](const char *n, char, int *V){ if(V==nullptr || !ck.has(n)) return; ok = ck.get_Si(n,V) && ok; };

        // sediment: the registry of the grid first, the explicit lists after it
        if(p->S10>0 && !cfd_ckpt_read(p,ck,msg,"reg"))
        return false;

        fields(rd,ri);
        ok = ck.has("eta") && ck.has("UH") && ck.has("WL") && ok;
        pmom->ckpt_restored();

        // mesh refinement: the patches, then level 0 once more (the regrid to the layout of the
        // checkpoint restricted its patches)
        if(pamr!=nullptr)
        {
            if(!pamr->ckpt_read(ck,msg))
            return false;
            fields(rd,ri);

            // sediment: the arrays of the level-0 sediment as well (the regrid restricted the bed of the patches)
            if(p->S10>0 && !cfd_ckpt_read(p,ck,msg,"reg"))
            return false;
        }

        // the 6DOF bodies: their state, the trimesh at the pose
        if(p->X10>0)
        {
            if(!ck.has("sixdof") || !p6dof->ckpt_restore(p,pgc,ck.get_blob("sixdof")))
            {
                msg = "the 6DOF bodies of the checkpoint do not fit this run";
                return false;
            }
            if(p6dof->ckpt_slice()!=nullptr && ck.has("sixdof_slice"))
            ok = ck.get_S("sixdof_slice",p6dof->ckpt_slice()) && ok;
            
            // X 402 1: the pressure head of the restored hull pressure (sixdof_sflow::pressure_head)
            if(p->X10==3 && p->X402>=1 && p6dof->ckpt_slice()!=nullptr)
            {
            const double rg = p->W1*fabs(p->W22);
            const double *pr = p6dof->ckpt_slice();
            
            for(int n=0; n<p->imax*p->jmax; ++n)
            b->pbh.V[n] = pr[n]/rg;
            }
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

        // sediment (S 10)
        if(p->S10>0)
        {
            if(!ck.has("sediment") || !psed->ckpt_restore(p,pgc,ck.get_blob("sediment")))
            {
                msg = "the checkpoint has no sediment state that fits this run (S 10)";
                return false;
            }
            const vector<vector<double>> sr = ck.same_decomposition() ? vector<vector<double>>{ck.get_rank_blob("sediment_rank",p->mpirank)}
                                                                      : ck.get_rank_blobs("sediment_rank");
            psed->ckpt_rank_restore(p,pgc,sr,ck.same_decomposition());
            if(p->DFBED!=nullptr && ck.has("DFBED"))
            ok = ck.get_Si("DFBED",p->DFBED) && ok;
        }

        // REEF3D::HYDRO: the volume budget
        if(b->hydro!=nullptr)
        {
            if(!ck.has("hydro") || !b->hydro->ckpt_restore(ck.get_blob("hydro")))
            {
                msg = "the checkpoint has no HYDRO budget that fits this run (R 10 - R 50)";
                return false;
            }

            if(b->hydro->sewer!=nullptr && (!ck.has("hydro_sewer") || !b->hydro->sewer->ckpt_restore(ck.get_blob("hydro_sewer"))))
            {
                msg = "the checkpoint has no sewer network that fits this run (R 120, hydro_sewer.inp, hydro_sewer_inlets.dat)";
                return false;
            }

            if(b->hydro->ground!=nullptr && (!ck.has("hydro_ground") || !b->hydro->ground->restore(ck.get_blob("hydro_ground"))))
            {
                msg = "the checkpoint has no groundwater that fits this run (R 130, groundwater.dat)";
                return false;
            }
        }

        // REEF3D::HYDRO coupled (R 100 2)
        if(pcpl!=nullptr)
        {
            if(!ck.has("hydro_couple") || !pcpl->ckpt_restore(p,b,ck.get_blob("hydro_couple")))
            {
                msg = "the checkpoint has no catchment model (R 100 2) that fits this run";
                return false;
            }
        }

        // ice floes (A 380)
        if(b->ice!=nullptr)
        if(!ck.has("ice") || !b->ice->ckpt_restore(p,ck.get_blob("ice")))
        {
            msg = "the checkpoint has no ice floe state that fits this run (A 380)";
            return false;
        }

        // hydraulic structures (A 238 1)
        if(b->struc!=nullptr)
        if(!ck.has("structures") || !b->struc->ckpt_restore(ck.get_blob("structures")))
        {
            msg = "the checkpoint has no structures that fit this run (A 238, structures.dat)";
            return false;
        }

        // transport of substances (A 245 1)
        if(b->trans!=nullptr)
        if(!ck.has("transport") || !b->trans->ckpt_restore(ck.get_blob("transport")))
        {
            msg = "the checkpoint has no substances that fit this run (A 245, transport.dat)";
            return false;
        }

        // the state of the boundary conditions: on the same decomposition (else they start again)
        if(ck.same_decomposition())
        pflow->ckpt_restore(p,ck.get_rank_blob("ioflow",p->mpirank));

        // SFLOW on a device (N 60): its state, restored in device_ini. A checkpoint of the device holds the fields
        // of the host but not the internal arrays of the CPU step (the semi-implicit one): it restarts on the device
        device_ckpt.clear();
        if(ck.has("sflow_device"))
        {
            if(p->N60==0)
            {
                msg = "the checkpoint is of SFLOW on a device (N 60 "+std::to_string(int(ck.get_scalar("sflow_device_a270",0.0)))+"): it restarts on the device";
                return false;
            }
            device_ckpt = ck.get_rank_blob("sflow_device",p->mpirank);
        }
        return ok;
    };

    h.printer_state = [this](vector<double> &v){ pprintbed->ckpt_state(v); };
    h.printer_restore = [this](const vector<double> &v){ size_t k=0; pprintbed->ckpt_restore(v,k); };

    h.flush = [this,b]()
    {
        pprint->flush_outputs();
        if(b->ice!=nullptr)
        b->ice->flush_outputs();
        if(b->struc!=nullptr)
        b->struc->flush();
        if(b->trans!=nullptr)
        b->trans->flush();
        if(pamr!=nullptr)
        pamr->flush_outputs();
        if(pcpl!=nullptr)
        pcpl->flush();
        if(pcoral!=nullptr)
        pcoral->flush();
        mainlogout.flush();
    };

    h.loadmap = [this](lexer *pp)
    {
        if(pamr!=nullptr)
        pamr->write_loadmap(pp);
    };

    rck = new reefrun_ckpt(p,pgc,std::move(h));
    return *rck;
}
