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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"printer_fnpf.h"
#include"fnpf_iwave.h"
#include"lagoon_output.h"
#include"output_folder.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"fnpf_force_ale.h"
#include"ioflow.h"
#include"fnpf_print_wsf.h"
#include"fnpf_print_wsf_theory.h"
#include"fnpf_print_wsfline.h"
#include"fnpf_print_wsfline_y.h"
#include"fnpf_vtp_fsf.h"
#include"fnpf_vtp_bed.h"
#include"fnpf_scour.h"
#include"fnpf_breaking_log.h"
#include"fnpf_print_Hs.h"
#include"fnpf_vel_probe.h"
#include"fnpf_vel_probe_theory.h"
#include"fnpf_runup.h"
#include"potentialfile_out.h"
#include"fnpf_state.h"
#include"fnpf_print_kinematics.h"
#include"fnpf_print_scour.h"
#include<sys/stat.h>
#include<sys/types.h>
#include<sstream>
#include<cstdio>
#include<cstring>

printer_fnpf::printer_fnpf(lexer* p, fdm_fnpf *c, ghostcell *pgc)
{
    pg = pgc;
    switch (p->P10)
    {
        case vtk3D::type::none: case vtk3D::type::vtr:
            outputFormat = new vtk3D();
            break;
        case vtk3D::type::vtu: default:
            outputFormat = new vtu3D();
            break;
        case vtk3D::type::vts:
            outputFormat = new vts3D();
            break;
    }

    if(p->I40==0)
    {
        p->printtime=0.0;
        p->sedprinttime=0.0;
        p->fsfprinttime=0.0;
        p->probeprinttime=0.0;
        p->stateprinttime=0.0;
        p->exportprinttime=0.0;
    }

    printcount=0;

    p->Darray(printtime_wT,p->P35);
    p->Darray(printfsftime_wT,p->P185);
    nP35 = p->P35;
    nP185 = p->P185;

    for(int qn=0; qn<p->P35; ++qn)
        printtime_wT[qn] = p->P35_ts[qn];

    for(int qn=0; qn<p->P185; ++qn)
        printfsftime_wT[qn] = p->P185_ts[qn];


    // P 18: the volume in the LAGOON store for every 3D output (P 10 > 0: VTU, VTS, VTR)
    if(p->P18>0 && p->P10!=vtk3D::type::none)
        plagoon = new lagoon_output(p,pgc,"FNPF");


    pwsf = new fnpf_print_wsf(p,c);

    pwsf_theory = new fnpf_print_wsf_theory(p,c,pgc);

    pwsfline = new fnpf_print_wsfline(p,c,pgc);

    pwsfline_y = new fnpf_print_wsfline_y(p,c,pgc);

    if(p->P65>0)
        pvel = new fnpf_vel_probe(p,c);

    if(p->P66>0)
     pveltheo = new fnpf_vel_probe_theory(p,c);

    if(p->P83>0 || p->P84>0)
        pscour = new fnpf_print_scour(p,c);

    if(p->P230>0)
        ppotentialfile = new potentialfile_out(p,c,pgc);

    if(p->P180==1)
        pfsf = new fnpf_vtp_fsf(p,c,pgc);

    pbed = new fnpf_vtp_bed(p,c,pgc);

    // P 187: scour parameters in the bed output, written with the free surface, P 198: scour gauges
    // (not with mesh refinement)
    const bool scour = p->P187==1 || p->P198>0;

    if(scour && p->G1>0 && p->mpirank==0)
        cout<<"FNPF scour (P 187, P 198) is not available with mesh refinement (G 1), off"<<endl;

    if(scour && p->G1<=0)
    {
        pscourbed = new fnpf_scour(p,c,pgc);

        if(p->P187==1)
        pbed->scour = pscourbed;
    }

    if(p->P40>0)
        pstate=new fnpf_state(p,c,pgc);

    if(p->P59==1)
        pbreaklog=new fnpf_breaking_log(p,c,pgc);

    if(p->P85>0)
    {
        pforce_ale = new fnpf_force_ale*[p->P85];
        nale = p->P85;

        for(n=0;n<p->P85;++n)
            pforce_ale[n] = new fnpf_force_ale(p,c,pgc,n);

        for(n=0;n<p->P85;++n)
            pforce_ale[n]->ini(p,c,pgc);
    }

    if(p->P88>0)
    {
        pkin = new fnpf_print_kinematics*[p->P88];
        nkin = p->P88;

        for(n=0;n<p->P88;++n)
            pkin[n] = new fnpf_print_kinematics(p,c,pgc,n);

        for(n=0;n<p->P88;++n)
            pkin[n]->ini(p,c,pgc);
    }

    if(p->P110==1)
        phs = new fnpf_print_Hs(p,c->Hs);

    if(p->P140>0)
    {
        prunup = new fnpf_runup*[p->P140];
        nrunup = p->P140;

        for(n=0;n<p->P140;++n)
            prunup[n]=new fnpf_runup(p,c,pgc,n);

        for(n=0;n<p->P140;++n)
            prunup[n]->ini(p,c,pgc);
    }
}

void printer_fnpf::start(lexer* p, fdm_fnpf* c,ghostcell* pgc, ioflow *pflow)
{
    // a device holds the state (N 60): eta (1) or the slices of the state (2) for what is written now; full: with
    // the potential and the 3D velocities for the outputs that read them
    auto st = [&](int level){ if(c->state_fill) c->state_fill(p,pgc,level); };
    auto full = [&](){ if(c->state_fill) { c->state_fill(p,pgc,2); if(c->vel3D_fill) c->vel3D_fill(p,pgc); } };

    if(c->state_fill)
    {
        if(p->P51>0 || p->P110==1)
        st(1);

        // the point outputs (P 65, P 85, P 88, P 140) read the columns around their points (fdm_fnpf::vel3D_local)
        const bool pts = p->P65>0 || (p->count>0 && p->P140>0) || (p->count>0 && (p->P85>0 || p->P88>0));

        if(p->P66>0 || pscour!=nullptr || pscourbed!=nullptr || p->P59==1)
        full();
        else
        if(pts && !(c->vel3D_local && c->vel3D_local(p,pgc)))
        full();

        const bool pr = (p->count%p->P20==0 && p->P30<0.0 && p->P34<0.0 && p->P20>0)
                     || ((p->simtime>p->printtime && p->P30>0.0 && p->P34<0.0) || (p->count==0 &&  p->P30>0.0));
        bool pi = false;
        for(int qn=0; qn<p->P35; ++qn)
        if(p->simtime>printtime_wT[qn] && p->simtime>=p->P35_ts[qn] && p->simtime<=(p->P35_te[qn]+0.5*p->P35_dt[qn]))
        pi = true;

        bool pfs = (((p->count%p->P181==0 && p->P182<0.0 && p->P180==1 )|| (p->count==0 &&  p->P182<0.0 && p->P180==1)) && p->P181>0)
                || ((p->simtime>p->fsfprinttime && p->P182>0.0 && p->P180==1) || (p->count==0 &&  p->P182>0.0 && p->P180==1));
        if(p->P180==1)
        {
        for(int qn=0; qn<p->P184; ++qn)
        if(p->count%p->P184_dit[qn]==0 && p->count>=p->P184_its[qn] && p->count<=(p->P184_ite[qn]))
        pfs = true;

        for(int qn=0; qn<p->P185; ++qn)
        if(p->simtime>printfsftime_wT[qn] && p->simtime>=p->P185_ts[qn] && p->simtime<=(p->P185_te[qn]+0.5*p->P185_dt[qn]))
        pfs = true;
        }

        const bool pbd = (p->count==0 && p->P187!=1) || !bed_printed;
        const bool pln = ((p->P52>0 || p->P56>0) && p->count%p->P54==0 && p->P55<0.0)
                      || ((p->P52>0 || p->P56>0) && ((p->simtime>p->probeprinttime && p->P55>0.0) || (p->count==0 && p->P55>0.0)));
        const bool pst = (p->P40>0 && p->P41>0 && p->count%p->P41==0 && p->P42<0.0 && (p->P46==0 || (p->count>=p->P46_is && p->count<p->P46_ie)))
                      || (p->P40>0 && p->P42>0.0 && (p->simtime>p->stateprinttime || p->count==0) && (p->P47==0 || (p->simtime>=p->P47_ts && p->simtime<p->P47_te)));

        if(pr || pi || pfs || pbd || pst)
        full();

        if(pln)
        st(2);
    }

    // Gages
    if(p->P51>0)
    pwsf->height_gauge(p,c,pgc,c->eta);

    if(p->P50>0)
    pwsf_theory->height_gauge(p,c,pgc,pflow);

    if(p->P110==1)
    phs->start(p,pgc,c->eta,c->Hs);

    if(p->P65>0)
    pvel->start(p,c,pgc);

    if(p->P66>0)
    pveltheo->start(p,c,pgc,pflow);

    if(pscour!=nullptr)
    pscour->start(p,c,pgc);

    // P 187: bed velocity statistics, every time step
    if(pscourbed!=nullptr)
    {
    pscourbed->sample(p,c,pgc);
    pscourbed->gauges(p,pgc);
    }

    // Print out based on iteration
    if(p->count%p->P20==0 && p->P30<0.0 && p->P34<0.0 && p->P20>0)
    {
        print(p,c,pgc);
    }

    // Print out based on time
    if((p->simtime>p->printtime && p->P30>0.0 && p->P34<0.0) || (p->count==0 &&  p->P30>0.0))
    {
        print(p,c,pgc);

        p->printtime+=p->P30;
    }

    // Print out based on time interval
    if(p->P35>0)
    for(int qn=0; qn<p->P35; ++qn)
    if(p->simtime>printtime_wT[qn] && p->simtime>=p->P35_ts[qn] && p->simtime<=(p->P35_te[qn]+0.5*p->P35_dt[qn]))
    {
        print(p,c,pgc);

        printtime_wT[qn]+=p->P35_dt[qn];
    }

    // Print FSF
    if(((p->count%p->P181==0 && p->P182<0.0 && p->P180==1 )|| (p->count==0 &&  p->P182<0.0 && p->P180==1)) && p->P181>0)
    {
        print_fsf(p,c,pgc);
    }


    if((p->simtime>p->fsfprinttime && p->P182>0.0 && p->P180==1) || (p->count==0 &&  p->P182>0.0 && p->P180==1))
    {
        print_fsf(p,c,pgc);
        p->fsfprinttime+=p->P182;
    }

    if(p->P180==1 && p->P184>0)
    for(int qn=0; qn<p->P184; ++qn)
    if(p->count%p->P184_dit[qn]==0 && p->count>=p->P184_its[qn] && p->count<=(p->P184_ite[qn]))
    {
        print_fsf(p,c,pgc);
    }

    if(p->P180==1 && p->P185>0)
    for(int qn=0; qn<p->P185; ++qn)
    if(p->simtime>printfsftime_wT[qn] && p->simtime>=p->P185_ts[qn] && p->simtime<=(p->P185_te[qn]+0.5*p->P185_dt[qn]))
    {
        print_fsf(p,c,pgc);

        printfsftime_wT[qn]+=p->P185_dt[qn];
    }

    // Print BED: at the start, and at the first output of a restart (I 45: a new LAGOON store, the bed of the
    // earlier one stays with it)
    // (with P 187 the bed is written with the free surface: here only when that has not happened yet)
    if((p->count==0 && p->P187!=1) || !bed_printed)
    {
    if(pbed->scour!=nullptr)
    pscourbed->evaluate(p,pgc);
    pbed->start(p,c,pgc,pflow);
    bed_printed = true;
    }


    // Gages
    if((p->P52>0 && p->count%p->P54==0 && p->P55<0.0) || ((p->P52>0 && p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0)))
    pwsfline->start(p,c,pgc,pflow,c->eta);

    if((p->P56>0 && p->count%p->P54==0 && p->P55<0.0) || ((p->P56>0 && p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0)))
    pwsfline_y->start(p,c,pgc,pflow,c->eta);


    // Print state out based on iteration
    if(p->P40>0 && p->P41>0 && p->count%p->P41==0 && p->P42<0.0 && (p->P46==0 || (p->count>=p->P46_is && p->count<p->P46_ie)))
    {
        pstate->write(p,c,pgc);
    }

    // Print state out based on time
    if(p->P40>0 && p->P42>0.0 && (p->simtime>p->stateprinttime || p->count==0) && (p->P47==0 || (p->simtime>=p->P47_ts && p->simtime<p->P47_te)))
    {
        pstate->write(p,c,pgc);

        p->stateprinttime+=p->P42;
    }

    if((p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0))
    p->probeprinttime+=p->P55;

    if(p->P59==1)
    pbreaklog->write(p,c,pgc);

    // ALE force: calculated every step, written every P 80 steps
    if(p->count>0)
    for(n=0;n<p->P85;++n)
    pforce_ale[n]->start(p,c,pgc);

    // print kinematics: calculated every step, written every P 80 steps
    if(p->count>0)
    for(n=0;n<p->P88;++n)
    pkin[n]->start(p,c,pgc);

    // Runup
    if(p->count>0)
    for(n=0;n<p->P140;++n)
    prunup[n]->start(p,c,pgc);
}

void printer_fnpf::print_stop(lexer* p, fdm_fnpf *c, ghostcell* pgc)
{
    if(c->state_fill)
    {
    c->state_fill(p,pgc,2);
    if(c->vel3D_fill)
    c->vel3D_fill(p,pgc);
    }

    if(p->P180==1)
    print_fsf(p,c,pgc);

    print(p,c,pgc);

    if(pscourbed!=nullptr)
        pscourbed->gauge_flush();

    if(plagoon)  // the last output of the LAGOON store is counted
        plagoon->finish(p,pgc);
    lagoon_output::finish_all(p,pgc);  // and those of the free surface and bed
}

void printer_fnpf::print_end(lexer* p, fdm_fnpf *c, ghostcell* pgc)
{
    if(pscourbed!=nullptr)
        pscourbed->gauge_flush();

    // the state at the end of the run, also when it ends between two outputs (N 45 before P 30)
    const bool volume = (p->P20>0 && p->P30<0.0 && p->P34<0.0) || p->P30>0.0 || p->P35>0;
    const bool fsf = p->P180==1 && (p->P181>0 || p->P182>0.0 || p->P184>0 || p->P185>0);

    if(fsf && last_fsf!=p->count)
        print_fsf(p,c,pgc);

    if(volume && last_print!=p->count)
        print(p,c,pgc);
}

void printer_fnpf::print_fsf(lexer* p, fdm_fnpf *c, ghostcell* pgc)
{
    // the two-layer model (A 450) prints its own surface and interface VTP with the same keys
    if(p->A450==0)
    pfsf->start(p,c,pgc);
    last_fsf = p->count;

    // P 187: the bed with the scour parameters at the free-surface frequency
    if(pscourbed!=nullptr && p->P187==1)
    {
    pscourbed->evaluate(p,pgc);
    pbed->start(p,c,pgc,nullptr);
    bed_printed = true;
    }
}

void printer_fnpf::print(lexer* p, fdm_fnpf *c, ghostcell* pgc)
{
    last_print = p->count;

    // A 450: the single-layer potential is not computed; the two-layer model writes
    // the volume of its own grid (the LAGOON store, P 18) at the same print times
    if(piw!=nullptr)
    {
        piw->print_volume(p,pgc,plagoon);
        return;
    }

    if(p->P10==vtk3D::type::vtu || p->P10==vtk3D::type::vts)
    {
        // the 3D velocities for this output when they are not stored (fnpf_memory.h)
        const bool vel_tmp = c->vel3D_make(p,pgc);
        
        SLICELOOP4
        {
            if(c->breaking(i,j)==1)
                c->breaking_print(i,j)=1.0;
            else if(c->breaking(i,j)==0)
                c->breaking_print(i,j)=0.0;
        }

        //
        pgc->start7V(p,c->Fi,c->bc,250);
        pgc->gcsl_start4(p,c->WL,50);
        pgc->gcsl_start4(p,c->bed,50);
        pgc->gcsl_start4(p,c->breaking_print,50);
        if(p->P23==1)
        pgc->start4(p,c->test,1);

        i=-1;
        j=-1;
        if(i+p->origin_i==-1 && j+p->origin_j==-1 )
            c->WL(i,j) = c->WL(i+1,j+1);


        //----------

        outputFormat->extent(p,pgc);

        int num=0;
        if(p->P15==1)
            num = printcount;
        else if(p->P15==2)
            num = p->count;

        const bool files = lagoon_output::vtu_files(p);  // P 18 1: the store instead (until it gives up)
        if(p->mpirank==0 && files)
        {
            outputFormat->folder("FNPF");  // the folder with the first file
            parallel(p,num);
        }

        if(initial_print)
        {
            n=0;
            offset[n]=0;
            ++n;

            // velocity
            offset[n]=offset[n-1]+3*sizeof(float)*p->pointnum+sizeof(int);
            ++n;

            // scalars

            // Fi
            offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
            ++n;

            // elevation
            offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
            ++n;

            // test
            if(p->P23==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }
            
            // breaking
            if(p->P310==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }
            
            // breaking viscosity
            if(p->P311==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            // Hs
            if(p->P110==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            // solid
            if(p->P25==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            outputFormat->offset(p,offset,n);

            initial_print = false;
        }
        //---------------------------------------------
        std::stringstream result;

        outputFormat->beginning(p,result);

        n=0;
        result<<"<PointData>\n";
        result<<"<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;

        if(p->A10==3)
        {
            result<<"<DataArray type=\"Float32\" Name=\"Fi\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }

        result<<"<DataArray type=\"Float32\" Name=\"elevation\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;

        if(p->P23==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"test\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }
        
        if(p->P310==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"breaking\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }
        
        if(p->P311==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"vb\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }

        if(p->P110==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"Hs\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }

        if(p->P25==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"solid\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }
        result<<"</PointData>\n";

        outputFormat->ending(result,offset,n);

        file_offset = result.str().length();
        const size_t data_start = file_offset;  // the appended data begins here
        const size_t total_size = file_offset + offset[n] + 27;
        buffer.resize(total_size);
        std::memcpy(&buffer[0], result.str().data(), file_offset);
        //----------------------------------------------------------------------------

        //  Velocities
        iin=3*sizeof(float)*p->pointnum;
        std::memcpy(&buffer[file_offset],&iin,sizeof(int));
        file_offset+=sizeof(int);
        if(p->j_dir==1)
        TPLOOP
        {
            // U
            ffn=float(c->U[FIJKp1]);
            
            if(k==-1 && j==-1)
            ffn=float(c->U[FIJp1Kp1]);
            
            if(i==-1 && j==-1 && k==-1)
            ffn=float(c->U[FIp1Jp1Kp1]);
            
            if(i==-1 && j==-1 && k>-1)
            ffn=float(c->U[FIp1Jp1K]);
            
            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
            
            // V
            ffn=float(c->V[FIJKp1]);
            
            if(k==-1 && j==-1)
            ffn=float(c->V[FIJp1Kp1]);
            
            if(i==-1 && j==-1 && k==-1)
            ffn=float(c->V[FIp1Jp1Kp1]);
            
            if(i==-1 && j==-1 && k>-1)
            ffn=float(c->V[FIp1Jp1K]);
            
            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
            
            // W
            ffn=float(c->W[FIJKp1]);
            
            if(k==-1 && j==-1)
            ffn=float(c->W[FIJp1Kp1]);
            
            if(i==-1 && j==-1 && k==-1)
            ffn=float(c->W[FIp1Jp1Kp1]);
            
            if(i==-1 && j==-1 && k>-1)
            ffn=float(c->W[FIp1Jp1K]);
            
            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
        }
        
        if(p->j_dir==0)
        TPLOOP
        {
            // U
            if(j==-1)
            ffn=float(c->U[FIJp1Kp1]);
            
            if(j==0)
            ffn=float(c->U[FIJKp1]);
            
            if(k==-1 && j==-1)
            ffn=float(c->U[FIJp1Kp1]);
            
            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
            
            // V
            ffn=float(c->V[FIJKp1]);
            
            if(k==-1 && j==-1)
            ffn=float(c->V[FIJp1Kp1]);
            
            if(i==-1 && j==-1 && k==-1)
            ffn=float(c->V[FIp1Jp1Kp1]);
            
            if(i==-1 && j==-1 && k>-1)
            ffn=float(c->V[FIp1Jp1K]);
            
            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
            
            // W
            ffn=float(c->W[FIJKp1]);
            
            if(k==-1 && j==-1)
            ffn=float(c->W[FIJp1Kp1]);
            
            if(i==-1 && j==-1 && k==-1)
            ffn=float(c->W[FIp1Jp1Kp1]);
            
            if(i==-1 && j==-1 && k>-1)
            ffn=float(c->W[FIp1Jp1K]);
            
            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
        }

        //  Fi
        iin=sizeof(float)*p->pointnum;
        std::memcpy(&buffer[file_offset],&iin,sizeof(int));
        file_offset+=sizeof(int);
        if(p->j_dir==1)
            TPLOOP
            {
                ffn=float(c->Fi[FIJKp1]);

                if(k==-1 && j==-1)
                ffn=float(c->Fi[FIJp1Kp1]);
                
                if(i==-1 && j==-1 && k==-1)
                ffn=float(c->Fi[FIp1Jp1Kp1]);
                
                if(i==-1 && j==-1 && k>-1)
                ffn=float(c->Fi[FIp1Jp1K]);
            
                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        else if(p->j_dir==0)
            TPLOOP
            {
                if(j==-1)
                    ffn=float(c->Fi[FIJp1Kp1]);
                if(j==0)
                    ffn=float(c->Fi[FIJKp1]);
                if(k==-1 && j==-1)
                    ffn=float(c->Fi[FIJp1Kp1]);
                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }

        //  elevation
        iin=3*sizeof(float)*p->pointnum;
        std::memcpy(&buffer[file_offset],&iin,sizeof(int));
        file_offset+=sizeof(int);
        TPLOOP
        {
            ffn=float(p->ZN[KP1]*c->WL(i,j) + c->bed(i,j));
            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
        }

        //  test
        if(p->P23==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                ffn=float(p->ipol4_a(c->test));
                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }
        
        // breaking
        if(p->P310==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                ffn=float(p->ipol4_a_sliceint(c->breaking));
                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }
        
        // breaking viscosity
        if(p->P311==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                ffn=float(p->ipol4_a_slice(c->vb));
                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        //  Hs
        if(p->P110==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                ffn=float(p->sl_ipol4(c->Hs));
                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        //  solid
        if(p->P25==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                ffn=float(1.0);
                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        outputFormat->structureWrite(p,c,buffer,file_offset);

        //---------------------------------------------

        if(plagoon)
            plagoon->vtu_piece(p,pgc,buffer,data_start,num);

        outputFormat->fileName(name,sizeof(name),"FNPF",num,p->mpirank+1);

        if(lagoon_output::vtu_files(p))
        {
            output_folder_of(name);  // the folder with the first file
            writeFile(name, total_size);
        }

        // the store gave up at this output (its first, or a rank could not write): the pieces are
        // written above, and their parallel file now, after them
        if(p->mpirank==0 && !files && lagoon_output::vtu_files(p))
            parallel(p,num);
        
        release_buffer();
        
        if(vel_tmp)
        c->vel3D_free(p);

        ++printcount;
    }
}

// the mesh refinement: the wave gauges (P 51) and the velocity probes (P 65) on the finest grid
void printer_fnpf::amr_columns(lexer *p, const amr_column_lookup *amr)
{
    pwsf->amr = amr;
    if(p->P65>0)
    pvel->amr = amr;
}

// checkpoints (P 48, I 45): the file numbers of the outputs and the print windows (P 35, P 185)
void printer_fnpf::ckpt_state(std::vector<double> &v)
{
    v.clear();
    v.push_back(printcount);
    v.push_back(pfsf!=nullptr ? pfsf->print_counter() : 0);
    v.push_back(pbed!=nullptr ? pbed->print_counter() : 0);
    v.push_back(nP35);
    for(int qn=0; qn<nP35; ++qn)
    v.push_back(printtime_wT[qn]);
    v.push_back(nP185);
    for(int qn=0; qn<nP185; ++qn)
    v.push_back(printfsftime_wT[qn]);
    if(pscour!=nullptr)
    pscour->ckpt_state(v);   // the scour gauges P 83, P 84
    // ALE forces P 85, kinematics P 88, run-up P 140
    for(int n=0; n<nale; ++n)
    pforce_ale[n]->ckpt_state(v,pg);
    for(int n=0; n<nkin; ++n)
    pkin[n]->ckpt_state(v,pg);
    for(int n=0; n<nrunup; ++n)
    prunup[n]->ckpt_state(v,pg);
}

void printer_fnpf::ckpt_restore(const std::vector<double> &v)
{
    size_t q=0;
    auto nx = [&]() { return q<v.size() ? v[q++] : 0.0; };
    printcount = int(nx());
    const int a = int(nx()), b = int(nx());
    if(pfsf!=nullptr) pfsf->print_counter() = a;
    if(pbed!=nullptr) pbed->print_counter() = b;
    const int n35 = int(nx());
    for(int qn=0; qn<n35; ++qn)
    {
        const double t = nx();
        if(qn<nP35) printtime_wT[qn] = t;
    }
    const int n185 = int(nx());
    for(int qn=0; qn<n185; ++qn)
    {
        const double t = nx();
        if(qn<nP185) printfsftime_wT[qn] = t;
    }
    if(pscour!=nullptr)
    pscour->ckpt_restore(v,q);
    for(int n=0; n<nale; ++n)
    pforce_ale[n]->ckpt_restore(v,q);
    for(int n=0; n<nkin; ++n)
    pkin[n]->ckpt_restore(v,q);
    for(int n=0; n<nrunup; ++n)
    prunup[n]->ckpt_restore(v,q);
}

void printer_fnpf::flush_outputs()
{
    if(pwsf!=nullptr)
    pwsf->flush_files();
}
