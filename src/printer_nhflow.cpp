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

#include"printer_nhflow.h"
#include"reefamr_rim.h"
#include"amr_grid_lookup.h"
#include"lagoon_output.h"
#include"output_folder.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"sediment.h"
#include"nhflow_print_wsf.h"
#include"gage_discharge_section.h"
#include"nhflow_vtp_fsf.h"
#include"netcdf_output.h"
#include"nhflow_vtp_bed.h"
#include"nhflow_scour.h"
#include"nhflow_state.h"
#include"nhflow_print_wsf_theory.h"
#include"nhflow_print_wsfline.h"
#include"nhflow_print_wsfline_y.h"
#include"nhflow_print_timeavg_wsfline.h"
#include"nhflow_print_timeavg_wsfline_y.h"
#include"nhflow_timeavg_vel_profile.h"
#include"nhflow_print_runup_gage_x.h"
#include"nhflow_print_runup_max_gage_x.h"
#include"nhflow_profile_u.h"
#include"nhflow_depavg_vel_lineprobe.h"
#include"nhflow_depandtime_avg_vel_lineprobe.h"
#include"nhflow_probe_vel.h"
#include"nhflow_print_scour.h"
#include"nhflow_probe_vel_theory.h"
#include"nhflow_probe_press.h"
#include"nhflow_print_Hs.h"
#include"nhflow_turbulence.h"
#include"nhflow_force.h"
#include"nhflow_force_ale.h"
#include<sys/stat.h>
#include<sys/types.h>
#include<sstream>
#include<cstdio>
#include<cstring>

printer_nhflow::printer_nhflow(lexer* p, fdm_nhf *d, ghostcell *pgc)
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
        p->fsfsedprinttime=0.0;
        p->probeprinttime=0.0;
        p->stateprinttime=0.0;
        p->exportprinttime=0.0;
    }

    printcount=0;

    p->Darray(printtime_wT,p->P35);
    nP35 = p->P35;
    p->Iarray(printfsfiter_wI,p->P184);
    p->Darray(printfsftime_wT,p->P185);
    nP185 = p->P185;

    for(int qn=0; qn<p->P35; ++qn)
        printtime_wT[qn] = p->P35_ts[qn];

    for(int qn=0; qn<p->P185; ++qn)
        printfsftime_wT[qn] = p->P185_ts[qn];

    for(int qn=0; qn<p->P184; ++qn)
        printfsfiter_wI[qn] = p->P184_its[qn];



    // P 18: the volume in the LAGOON store for every 3D output (P 10 > 0: VTU, VTS, VTR)
    if(p->P18>0 && p->P10!=vtk3D::type::none)
        plagoon = new lagoon_output(p,pgc,"NHFLOW");

    pwsf = new nhflow_print_wsf(p,d);

    if(p->P167>0 && gage_discharge_section::available(p))
    pdischarge = new gage_discharge_section(p,pgc,"NHFLOW");

    else
    if(p->P167>0 && p->mpirank==0)
    cout<<"!!! P 167: the discharge gauges are for a Cartesian grid of one block without mesh refinement; no gauges !!!"<<endl;

    pwsf_theory = new nhflow_print_wsf_theory(p,d,pgc);

    pwsfline = new nhflow_print_wsfline(p,d,pgc);

    pwsfline_y = new nhflow_print_wsfline_y(p,d,pgc);

    if(p->P146>0)
    ptimeavgwsfline = new nhflow_print_timeavg_wsfline(p,d,pgc);

    if(p->P147>0)
    ptimeavgwsfline_y = new nhflow_print_timeavg_wsfline_y(p,d,pgc);

    if(p->P148>0)
    ptimeavgvelprofile = new nhflow_timeavg_vel_profile(p,d);
    
    if(p->P64>0)
    ppressprobe=new nhflow_probe_press(p,d);
    
    if(p->P65>0)
    pvel=new nhflow_probe_vel(p,d);

    if(p->P83>0 || p->P84>0)
    pscour = new nhflow_print_scour(p,d);

    if(p->P67>0)
    puprofile = new nhflow_profile_u(p,d);

    if(p->P144>0)
    pdepavgline = new nhflow_depavg_vel_lineprobe(p,d);

    if(p->P145>0)
    pdepandtimeavgline = new nhflow_depandtime_avg_vel_lineprobe(p,d);

    if(p->P66>0)
    pveltheo = new nhflow_probe_vel_theory(p,d);

    prunupx = new nhflow_print_runup_gage_x(p,d,pgc);

    prunupmaxx = new nhflow_print_runup_max_gage_x(p,d,pgc);

    if(p->P40>0)
    pstate = new nhflow_state(p,d,pgc);

    if(p->P81>0)
    {
        pforce = new nhflow_force*[p->P81];

        for(n=0;n<p->P81;++n)
        pforce[n] = new nhflow_force(p,d,pgc,n);
    }

    if(p->P85>0)
    {
        pforce_ale = new nhflow_force_ale*[p->P85];
        nale = p->P85;

        for(n=0;n<p->P85;++n)
        pforce_ale[n] = new nhflow_force_ale(p,d,pgc,n);

        for(n=0;n<p->P85;++n)
        pforce_ale[n]->ini(p,d,pgc);
    }

    if(p->P110==1)
    phs = new nhflow_print_Hs(p,d->Hs);

    if(p->P180==1 || p->P186>0)
    pfsf = new nhflow_vtp_fsf(p,d,pgc);

    // NetCDF (P 17)
    if(netcdf_output::on(p))
    pnc = new netcdf_output(p,pgc,"NHFLOW");

    pbed = new nhflow_vtp_bed(p);

    // P 187: scour parameters in the bed output, written with the free surface, P 198: scour gauges
    // (not with mesh refinement)
    const bool scour = p->P187==1 || p->P198>0;

    if(scour && p->G1>0 && p->mpirank==0)
        cout<<"NHFLOW scour (P 187, P 198) is not available with mesh refinement (G 1), off"<<endl;

    if(scour && p->G1<=0)
    {
        pscourbed = new nhflow_scour(p,d,pgc);

        if(p->P187==1)
        pbed->scour = pscourbed;
    }
}

void printer_nhflow::start(lexer* p, fdm_nhf* d, ghostcell* pgc, ioflow *pflow, nhflow_turbulence *pnhfturb, sediment *psed)
{
    // P 187, P 198: near-bed velocity statistics, every time step, and the scour gauges
    if(pscourbed!=nullptr)
    {
    pscourbed->sample(p,d,pgc);
    pscourbed->gauges(p,pgc);
    }

    // NetCDF (P 17)
    if(pnc!=nullptr)
    pnc->start(p,d,pgc);

    // Gages
    if(p->P51>0)
    pwsf->height_gauge(p,d,pgc,d->eta);

    // discharge gauges: the layer transports of the continuity equation
    if(pdischarge!=nullptr)
    pdischarge->start(p,pgc,[this,p,d](int ii, int jj)
    {
        double q=0.0;
        i=ii;
        j=jj;
        for(k=0;k<p->knoz;++k)
        q += p->DZN[KP]*d->FEx[IJK];
        return q;
    });

    if(p->P50>0)
    pwsf_theory->height_gauge(p,d,pgc,pflow);

    if(p->P110==1)
    phs->start(p,pgc,d->eta,d->Hs);

    if(p->P133>0)
    prunupx->start(p,d,pgc,pflow,d->eta);

    if(p->P134>0)
    prunupmaxx->start(p,d,pgc,pflow,d->eta);
    
    if(p->P64>0)
    ppressprobe->start(p,d,pgc);
    
    if(p->P65>0)
    pvel->start(p,d,pgc);

    if(pscour!=nullptr)
    pscour->start(p,d,pgc);

    if(p->P66>0)
    pveltheo->start(p,d,pgc,pflow);

    if(pfsf!=nullptr)
    pfsf->preproc(p,d,pgc);

    if(p->P186>0)
    {
    reefamr_rim r(p,rim);
    rim_fields(r,p,d,nullptr);
    pfsf->start_avg(p,d,pgc,psed);
    }

    // Print out based on iteration
    if(p->count%p->P20==0 && p->P30<0.0 && p->P34<0.0 && p->P20>0)
    {
        print(p,d,pgc,pnhfturb,psed);
    }

    // Print out based on time
    if((p->simtime>p->printtime && p->P30>0.0 && p->P34<0.0) || (p->count==0 &&  p->P30>0.0))
    {
        print(p,d,pgc,pnhfturb,psed);

        p->printtime+=p->P30;
    }

    // Print out based on sediment time
    if((p->sedtime>p->sedprinttime && p->P34>0.0 && p->P30<0.0) || (p->count==0 &&  p->P34>0.0))
    {
        print(p,d,pgc,pnhfturb,psed);

        p->sedprinttime+=p->P34;
    }

    // Print out based on time interval
    if(p->P35>0)
        for(int qn=0; qn<p->P35; ++qn)
            if(p->simtime>printtime_wT[qn] && p->simtime>=p->P35_ts[qn] && p->simtime<=(p->P35_te[qn]+0.5*p->P35_dt[qn]))
            {
                print(p,d,pgc,pnhfturb,psed);

                printtime_wT[qn]+=p->P35_dt[qn];
            }

    // Print FSF + Bed
    if(((p->count%p->P181==0 && p->P182<0.0 && p->P183<0.0 && p->P180==1 )|| (p->count==0 &&  p->P182<0.0 && p->P180==1)) && p->P181>0)
    {
        print_fsf(p,d,pgc,psed,pnhfturb);

        if(p->S10>0 || p->P187==1)
            print_bed(p,d,pgc,psed);
    }


    if((p->simtime>p->fsfprinttime && p->P182>0.0 && p->P183<0.0 && p->P180==1) || (p->count==0 && p->P182>0.0 && p->P180==1))
    {
        print_fsf(p,d,pgc,psed,pnhfturb);

        if(p->S10>0 || p->P187==1)
            print_bed(p,d,pgc,psed);

        p->fsfprinttime+=p->P182;
    }

    if((p->sedtime>p->fsfsedprinttime && p->P182<0.0 && p->P183>0.0 && p->P180==1) || (p->count==0 && p->P183>0.0))
    {
        print_fsf(p,d,pgc,psed,pnhfturb);

        if(p->S10>0 || p->P187==1)
        print_bed(p,d,pgc,psed);

        p->fsfsedprinttime+=p->P183;
    }

    if(p->P180==1 && p->P184>0)
        for(int qn=0; qn<p->P184; ++qn)
            if(p->count%p->P184_dit[qn]==0 && p->count>=p->P184_its[qn] && p->count<=(p->P184_ite[qn]))
            {
                print_fsf(p,d,pgc,psed,pnhfturb);

                if(p->S10>0 || p->P187==1)
                    print_bed(p,d,pgc,psed);
            }

    if(p->P180==1 && p->P185>0)
        for(int qn=0; qn<p->P185; ++qn)
            if(p->simtime>printfsftime_wT[qn] && p->simtime>=p->P185_ts[qn] && p->simtime<=(p->P185_te[qn]+0.5*p->P185_dt[qn]))
            {
                print_fsf(p,d,pgc,psed,pnhfturb);

                if(p->S10>0 || p->P187==1)
                    print_bed(p,d,pgc,psed);

                printfsftime_wT[qn]+=p->P185_dt[qn];
            }

    // Print BED
    // the fixed bed: at the start, and at the first output of a restart (I 45: a new LAGOON store)
    // (with P 187 the bed is written with the free surface: here only when that has not happened yet)
    if(((p->count==0 && p->P187!=1) || !bed_printed) && p->S10==0)
    print_bed(p,d,pgc,psed);


    // Gages
    if((p->P52>0 && p->count%p->P54==0 && p->P55<0.0) || ((p->P52>0 && p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0)))
        pwsfline->start(p,d,pgc,pflow,d->eta);

    if((p->P56>0 && p->count%p->P54==0 && p->P55<0.0) || ((p->P56>0 && p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0)))
        pwsfline_y->start(p,d,pgc,pflow,d->eta);

    if(p->P146>0)
        ptimeavgwsfline->start(p,d,pgc,pflow,d->eta);

    if(p->P147>0)
        ptimeavgwsfline_y->start(p,d,pgc,pflow,d->eta);

    if(p->P148>0)
        ptimeavgvelprofile->start(p,d,pgc);

    // Vel Profile
    if(p->P67>0 && ((p->count%p->P54==0 && p->P55<0.0) || (p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0)))
        puprofile->start(p,d,pgc);

    if(p->P144>0 && ((p->count%p->P54==0 && p->P55<0.0) || (p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0)))
        pdepavgline->start(p,d,pgc);

    if(p->P145>0)
        pdepandtimeavgline->start(p,d,pgc);


    // Print state out based on iteration
    if(p->P40>0 && p->P41>0 && p->count%p->P41==0 && p->P42<0.0 && (p->P46==0 || (p->count>=p->P46_is && p->count<p->P46_ie)))
    {
        pstate->write(p,d,pgc);
    }

    // Print sate out based on time
    if(p->P40>0 && p->P42>0.0 && (p->simtime>p->stateprinttime || p->count==0) && (p->P47==0 || (p->simtime>=p->P47_ts && p->simtime<p->P47_te)))
    {
        pstate->write(p,d,pgc);

        p->stateprinttime+=p->P42;
    }

    // Force box
    if((p->count==0 || p->count==p->count_statestart) && p->P81>0)
        for(n=0;n<p->P81;++n)
            pforce[n]->ini(p,d,pgc);

    if(p->count>1 && p->P81>0)
        for(n=0;n<p->P81;++n)
            pforce[n]->start(p,d,pgc);


    // ALE force: calculated every step, written every P 80 steps
    if(p->count>0)
        for(n=0;n<p->P85;++n)
            pforce_ale[n]->start(p,d,pgc);


    if((p->simtime>p->probeprinttime && p->P55>0.0)  || (p->count==0 &&  p->P55>0.0))
        p->probeprinttime+=p->P55;
}

void printer_nhflow::print_stop(lexer* p, fdm_nhf* d, ghostcell* pgc, ioflow *pflow, nhflow_turbulence *pnhfturb, sediment *psed)
{
    print(p,d,pgc,pnhfturb,psed);

    if(p->S10>0 || p->P187==1)
        print_bed(p,d,pgc,psed);

    if(p->P180==1)
        print_fsf(p,d,pgc,psed,pnhfturb);

    if(pscourbed!=nullptr)
        pscourbed->gauge_flush();

    if(plagoon)  // the last output of the LAGOON store is counted
        plagoon->finish(p,pgc);
    lagoon_output::finish_all(p,pgc);  // and those of the free surface and bed
}

void printer_nhflow::print_end(lexer* p, fdm_nhf* d, ghostcell* pgc, ioflow *pflow, nhflow_turbulence *pnhfturb, sediment *psed)
{
    if(pscourbed!=nullptr)
        pscourbed->gauge_flush();

    // the state at the end of the run, also when it ends between two outputs (N 45 before P 30)
    const bool volume = (p->P20>0 && p->P30<0.0 && p->P34<0.0) || p->P30>0.0 || p->P34>0.0 || p->P35>0;
    const bool fsf = p->P180==1 && (p->P181>0 || p->P182>0.0 || p->P183>0.0 || p->P184>0 || p->P185>0);

    if(fsf && last_fsf!=p->count)
    {
        print_fsf(p,d,pgc,psed,pnhfturb);

        if(p->S10>0 || p->P187==1)
            print_bed(p,d,pgc,psed);
    }

    if(volume && last_print!=p->count)
        print(p,d,pgc,pnhfturb,psed);
}

// multi-block grid: the fields of the outputs beyond the ring of the native grid (reefamr_rim.h)
void printer_nhflow::rim_fields(reefamr_rim &r, lexer *p, fdm_nhf *d, nhflow_turbulence *pnhfturb)
{
    if(!r.on())
    return;

    for(slice *f : {(slice*)&d->eta,(slice*)&d->WL,(slice*)&d->bed,(slice*)&d->depth,(slice*)&d->coastline,(slice*)&d->fs,(slice*)&d->Hs})
    r.plane(*f);

    for(double *f : {d->U,d->V,d->W,d->EV,d->EVH,d->test,d->CONC,d->SALT,d->TEMP,d->SOLID,d->FHB,d->FB})
    r.cells(f);

    r.nodes(d->P);
    r.nodes(d->omegaF);

    if(pnhfturb!=nullptr)
    {
    double *kin=nullptr, *eps=nullptr, *kn=nullptr, *en=nullptr, *tq[6]={};
    int *wetn=nullptr;
    pnhfturb->device_arrays(&kin,&eps,&kn,&en,&wetn,tq);
    r.cells(kin);
    r.cells(eps);
    }

    r.plane(p->wet);
}

void printer_nhflow::print_bed(lexer* p, fdm_nhf* d, ghostcell* pgc, sediment *psed)
{
    reefamr_rim r(p,rim);
    rim_fields(r,p,d,nullptr);

    if(pbed->scour!=nullptr)
    pscourbed->evaluate(p,pgc);

    pbed->start(p,d,pgc,psed);
    bed_printed = true;
}

void printer_nhflow::print_fsf(lexer* p, fdm_nhf* d, ghostcell* pgc, sediment *psed, nhflow_turbulence *pnhfturb)
{
    reefamr_rim r(p,rim);
    rim_fields(r,p,d,pnhfturb);

    pfsf->start(p,d,pgc,psed,pnhfturb);
    last_fsf = p->count;
}

void printer_nhflow::print(lexer* p, fdm_nhf *d, ghostcell* pgc, nhflow_turbulence *pnhfturb, sediment *psed)
{
    reefamr_rim r(p,rim);
    rim_fields(r,p,d,pnhfturb);

    last_print = p->count;

    if(p->P10==vtk3D::type::vtu || p->P10==vtk3D::type::vts)
    {
        /*
        - U, V, W
        - P
        - test
        - breaking
        */

        SLICELOOP4
        {
            if(d->breaking(i,j)>=1)
                d->breaking_print(i,j)=double(d->breaking(i,j));
            else if(d->breaking(i,j)==0)
                d->breaking_print(i,j)=0.0;
        }

        pgc->gcsl_start4(p,d->bed,50);
        pgc->gcsl_start4(p,d->breaking_print,50);
        if(d->test!=nullptr)
        pgc->start5V(p,d->test,1);

        i=-1;
        j=-1;
        if(i+p->origin_i==-1 && j+p->origin_j==-1 )
            d->WL(i,j) = d->WL(i+1,j+1);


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
            outputFormat->folder("NHFLOW");  // the folder with the first file
            parallel(p,d,pgc,pnhfturb,psed,num);
        }

        if(initial_print)
        {
            n=0;
            offset[n]=0;
            ++n;

            // velocity
            offset[n]=offset[n-1]+sizeof(float)*p->pointnum*3+sizeof(int);
            ++n;

            // scalars

            // P
            offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
            ++n;

            // k and eps
            pnhfturb->offset_ParaView(p,offset,n);

            // omega_sig
            if(p->P74==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            // elevation
            offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
            ++n;

            // test
            if(p->P23==1)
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

            if(p->P25==1 || p->P28==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            // ST_conc
            if(p->P26==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            // tracers (A 600): salinity, temperature
            for(int tr=0; tr<2; ++tr)
            if((tr==0 ? d->SALT : d->TEMP)!=nullptr)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            // floating
            if(p->P28==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }
            
            //  vrans
            if(p->B200==1)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }
            
            //  porosity (B 202 porous layers)
            if(p->B200==1 && p->B202>0)
            {
                offset[n]=offset[n-1]+sizeof(float)*p->pointnum+sizeof(int);
                ++n;
            }

            // Format specific structure
            outputFormat->offset(p,offset,n);

            initial_print=false;
        }
        //---------------------------------------------
        std::stringstream result;
        outputFormat->beginning(p,result);

        n=0;
        result<<"<PointData>\n";
        result<<"<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;

        result<<"<DataArray type=\"Float32\" Name=\"pressure\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;

        pnhfturb->name_ParaView(p,result,offset,n);

        if(p->P74==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"omega_sig\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }

        result<<"<DataArray type=\"Float32\" Name=\"elevation\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;

        if(p->P23==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"test\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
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

        if(p->P25==1 || p->P28==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"Heaviside\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }

        if(p->P26==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"ST_conc\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }

        for(int tr=0; tr<2; ++tr)
        if((tr==0 ? d->SALT : d->TEMP)!=nullptr)
        {
            result<<"<DataArray type=\"Float32\" Name=\""<<(tr==0 ? "salinity" : "temperature")<<"\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }

        if(p->P28==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"floating\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }
        
        if(p->B200==1)
        {
            result<<"<DataArray type=\"Float32\" Name=\"porstruc\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
            ++n;
        }
        
        if(p->B200==1 && p->B202>0)
        {
            result<<"<DataArray type=\"Float32\" Name=\"porosity\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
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
        TPLOOP
        {
            if(p->j_dir==0)
            {
                jj=j;
                j=0;
                ffn=float(0.25*(d->U[IJK]+d->U[Ip1JK]+d->U[IJKp1]+d->U[Ip1JKp1]));
                j=jj;
            }
            else if(p->j_dir==1)
                ffn=float(0.125*(d->U[IJK]+d->U[Ip1JK]+d->U[IJp1K]+d->U[Ip1Jp1K]
                            +  d->U[IJKp1]+d->U[Ip1JKp1]+d->U[IJp1Kp1]+d->U[Ip1Jp1Kp1]));

            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);

            if(p->j_dir==0)
            {
                jj=j;
                j=0;
                ffn=float(0.25*(d->V[IJK]+d->V[Ip1JK]+d->V[IJKp1]+d->V[Ip1JKp1]));
                j=jj;
            }
            else if(p->j_dir==1)
                ffn=float(0.125*(d->V[IJK]+d->V[Ip1JK]+d->V[IJp1K]+d->V[Ip1Jp1K]
                            +  d->V[IJKp1]+d->V[Ip1JKp1]+d->V[IJp1Kp1]+d->V[Ip1Jp1Kp1]));

            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);

            if(p->j_dir==0)
            {
                jj=j;
                j=0;
                ffn=float(0.25*(d->W[IJK]+d->W[Ip1JK]+d->W[IJKp1]+d->W[Ip1JKp1]));
                j=jj;
            }
            else if(p->j_dir==1)
                ffn=float(0.125*(d->W[IJK]+d->W[Ip1JK]+d->W[IJp1K]+d->W[Ip1Jp1K]
                            +  d->W[IJKp1]+d->W[Ip1JKp1]+d->W[IJp1Kp1]+d->W[Ip1Jp1Kp1]));

            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
        }

        //  P
        iin=sizeof(float)*p->pointnum;
        std::memcpy(&buffer[file_offset],&iin,sizeof(int));
        file_offset+=sizeof(int);
        TPLOOP
        {
            if(p->j_dir==0)
            {
                jj=j;
                j=0;
                ffn=float(0.5*(d->P[FIJKp1]+d->P[FIp1JKp1]));
                j=jj;
            }
            else if(p->j_dir==1)
                ffn=float(0.25*(d->P[FIJKp1]+d->P[FIp1JKp1] + d->P[FIJp1Kp1]+d->P[FIp1Jp1Kp1]));

            std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
            file_offset+=sizeof(float);
        }

        //  kin and eps
        pnhfturb->print_3D(p,d,pgc,buffer,file_offset);

        //  Omega_sig
        if(p->P74==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float((d->omegaF[FIJKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.5*(d->omegaF[FIJKp1]+d->omegaF[FIJp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        //  elevation
        iin=sizeof(float)*p->pointnum;
        std::memcpy(&buffer[file_offset],&iin,sizeof(int));
        file_offset+=sizeof(int);
        TPLOOP
        {
            ffn=float(p->ZN[KP1]*d->WL(i,j) + d->bed(i,j));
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
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(d->test[IJK]+d->test[Ip1JK]+d->test[IJKp1]+d->test[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(d->test[IJK]+d->test[Ip1JK]+d->test[IJp1K]+d->test[Ip1Jp1K]
                                +  d->test[IJKp1]+d->test[Ip1JKp1]+d->test[IJp1Kp1]+d->test[Ip1Jp1Kp1]));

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
                ffn=float(p->sl_ipol4(d->Hs));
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
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(d->SOLID[IJK]+d->SOLID[Ip1JK]+d->SOLID[IJKp1]+d->SOLID[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(d->SOLID[IJK]+d->SOLID[Ip1JK]+d->SOLID[IJp1K]+d->SOLID[Ip1Jp1K]
                                +  d->SOLID[IJKp1]+d->SOLID[Ip1JKp1]+d->SOLID[IJp1Kp1]+d->SOLID[Ip1Jp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        if(p->P25==1 || p->P28==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(d->FHB[IJK]+d->FHB[Ip1JK]+d->FHB[IJKp1]+d->FHB[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(d->FHB[IJK]+d->FHB[Ip1JK]+d->FHB[IJp1K]+d->FHB[Ip1Jp1K]
                                +  d->FHB[IJKp1]+d->FHB[Ip1JKp1]+d->FHB[IJp1Kp1]+d->FHB[Ip1Jp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        //  ST_conc
        if(p->P26==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(d->CONC[IJK]+d->CONC[Ip1JK]+d->CONC[IJKp1]+d->CONC[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(d->CONC[IJK]+d->CONC[Ip1JK]+d->CONC[IJp1K]+d->CONC[Ip1Jp1K]
                                +  d->CONC[IJKp1]+d->CONC[Ip1JKp1]+d->CONC[IJp1Kp1]+d->CONC[Ip1Jp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        //  tracers (A 600)
        for(int tr=0; tr<2; ++tr)
        if((tr==0 ? d->SALT : d->TEMP)!=nullptr)
        {
            const double *C = tr==0 ? d->SALT : d->TEMP;
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(C[IJK]+C[Ip1JK]+C[IJKp1]+C[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(C[IJK]+C[Ip1JK]+C[IJp1K]+C[Ip1Jp1K]
                                +  C[IJKp1]+C[Ip1JKp1]+C[IJp1Kp1]+C[Ip1Jp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        //  floating
        if(p->P28==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(d->FB[IJK]+d->FB[Ip1JK]+d->FB[IJKp1]+d->FB[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(d->FB[IJK]+d->FB[Ip1JK]+d->FB[IJp1K]+d->FB[Ip1Jp1K]
                                +  d->FB[IJKp1]+d->FB[Ip1JKp1]+d->FB[IJp1Kp1]+d->FB[Ip1Jp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }
        
        //  porstruc
        if(p->B200==1)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(d->PORSTRUC[IJK]+d->PORSTRUC[Ip1JK]+d->PORSTRUC[IJKp1]+d->PORSTRUC[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(d->PORSTRUC[IJK]+d->PORSTRUC[Ip1JK]+d->PORSTRUC[IJp1K]+d->PORSTRUC[Ip1Jp1K]
                                +  d->PORSTRUC[IJKp1]+d->PORSTRUC[Ip1JKp1]+d->PORSTRUC[IJp1Kp1]+d->PORSTRUC[Ip1Jp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }
        
        //  porosity (B 202 porous layers)
        if(p->B200==1 && p->B202>0)
        {
            iin=sizeof(float)*p->pointnum;
            std::memcpy(&buffer[file_offset],&iin,sizeof(int));
            file_offset+=sizeof(int);
            TPLOOP
            {
                if(p->j_dir==0)
                {
                    jj=j;
                    j=0;
                    ffn=float(0.25*(d->POR[IJK]+d->POR[Ip1JK]+d->POR[IJKp1]+d->POR[Ip1JKp1]));
                    j=jj;
                }
                else if(p->j_dir==1)
                    ffn=float(0.125*(d->POR[IJK]+d->POR[Ip1JK]+d->POR[IJp1K]+d->POR[Ip1Jp1K]
                                +  d->POR[IJKp1]+d->POR[Ip1JKp1]+d->POR[IJp1Kp1]+d->POR[Ip1Jp1Kp1]));

                std::memcpy(&buffer[file_offset],&ffn,sizeof(float));
                file_offset+=sizeof(float);
            }
        }

        // -----------------------

        outputFormat->structureWrite(p,d,buffer,file_offset);
        if(plagoon)
            plagoon->vtu_piece(p,pgc,buffer,data_start,num);

        outputFormat->fileName(name,sizeof(name),"NHFLOW",num,p->mpirank+1);

        if(lagoon_output::vtu_files(p))
        {
            output_folder_of(name);  // the folder with the first file
            writeFile(name, total_size);
        }

        // the store gave up at this output (its first, or a rank could not write): the pieces are
        // written above, and their parallel file now, after them
        if(p->mpirank==0 && !files && lagoon_output::vtu_files(p))
            parallel(p,d,pgc,pnhfturb,psed,num);
        
        release_buffer();

        ++printcount;
    }
}

// the mesh refinement: the wave gauges (P 51), the probes (P 64, P 65) and the forces (P 81) on the finest grid
void printer_nhflow::amr_columns(lexer *p, const amr_column_lookup *amr)
{
    pwsf->amr = amr;
    rim = amr->block_rim();
    if(p->P64>0)
    ppressprobe->amr = amr;
    if(p->P65>0)
    pvel->amr = amr;
    // the forces on the solids (P 81) on the finest grid
    for(int n=0; n<p->P81; ++n)
    pforce[n]->amr_attach(amr,nullptr);
}

// checkpoints (P 48, I 45): the file numbers of the outputs and the print windows (P 35, P 185)
void printer_nhflow::ckpt_state(std::vector<double> &v)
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
    if(prunupmaxx!=nullptr)
    prunupmaxx->ckpt_state(v);   // the largest run-up P 134
    for(int n=0; n<nale; ++n)
    pforce_ale[n]->ckpt_state(v,pg);   // the ALE forces P 85
}

void printer_nhflow::ckpt_restore(const std::vector<double> &v)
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
    if(prunupmaxx!=nullptr)
    prunupmaxx->ckpt_restore(v,q);
    for(int n=0; n<nale; ++n)
    pforce_ale[n]->ckpt_restore(v,q);
}

void printer_nhflow::flush_outputs()
{
    if(pwsf!=nullptr)
    pwsf->flush_files();

    if(pdischarge!=nullptr)
    pdischarge->flush_files();
}
