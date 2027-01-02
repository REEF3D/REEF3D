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

#include"sflow_vtp_fsf.h"
#include"reefamr_rim.h"
#include"amr_grid_lookup.h"
#include"lexer.h"
#include"fdm2D.h"
#include"met_forcing.h"
#include"hydro_sflow.h"
#include"sflow_transport.h"
#include"netcdf_output.h"
#include"slide2D.h"
#include"ghostcell.h"
#include"sediment.h"
#include"sflow_print_wsf.h"
#include"gage_discharge_section.h"
#include"sflow_print_wsf_theory.h"
#include"sflow_print_wsfline.h"
#include"sflow_print_wsfline_y.h"
#include"sflow_print_probe_da.h"
#include"sflow_turbulence.h"
#include"sflow_state.h"
#include"fnpf_print_Hs.h"
#include"sflow_print_max.h"
#include"lagoon_output.h"
#include"output_folder.h"
#include<vector>
#include"vtp_piece_buffer.h"
#include"gcsl_yskip.h"
#include<sstream>
#include<sys/stat.h>
#include<sys/types.h>

namespace
{
lagoon_surface *lagoon_free_surface = nullptr;  // P 18
}

sflow_vtp_fsf::sflow_vtp_fsf(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(p->I40==0)
    {
        p->printtime=0.0;
        p->probeprinttime=0.0;
        p->stateprinttime=0.0;
    }

    p->printcount=0;


    pwsf = new sflow_print_wsf(p,b);

    if(p->P167>0 && gage_discharge_section::available(p))
    pdischarge = new gage_discharge_section(p,pgc,"SFLOW");

    else
    if(p->P167>0 && p->mpirank==0)
    cout<<"!!! P 167: the discharge gauges are for a Cartesian grid of one block without mesh refinement; no gauges !!!"<<endl;

    pwsf_theory = new sflow_print_wsf_theory(p,b,pgc);

    pwsfline = new sflow_print_wsfline(p,b,pgc);

    pwsfline_y = new sflow_print_wsfline_y(p,b,pgc);

    pprobe = new sflow_print_probe_da(p,b,pgc);

    //if(p->P37>0)
        //pstate_restart = new sflow_state(p,b,pgc,1);

    if(p->P40>0)
        pstate = new sflow_state(p,b,pgc,0);

    if(p->P110==1)
        phs = new fnpf_print_Hs(p,b->Hs);

    // maxima of the run (P 112, P 115)
    if(sflow_print_max::active(p))
        pmax = new sflow_print_max(p,b,pgc);

    // NetCDF (P 17)
    if(netcdf_output::on(p))
        pnc = new netcdf_output(p,pgc,"SFLOW");
}

void sflow_vtp_fsf::start(lexer *p, fdm2D* b, ghostcell* pgc, ioflow *pflow, sflow_turbulence *pturb, sediment *psed)
{
    // maxima of the run (P 112, P 115): the state at the end of the step
    if(pmax!=nullptr && p->count>0)
        pmax->update(p,b,pgc);

    // Print out based on iteration
    if((p->count%p->P181==0 && p->P182<0.0 && p->P10>0 && p->P181>0)  || (p->count==0 &&  p->P182<0.0))
    {
        print2D(p,b,pgc,pturb,psed);
    }

    // Print out based on time
    if((p->simtime>p->printtime && p->P182>0.0 && p->P10>0) || (p->count==0 &&  p->P182>0.0))
    {
        print2D(p,b,pgc,pturb,psed);

        p->printtime+=p->P182;
    }

    // NetCDF (P 17)
    if(pnc!=nullptr)
        pnc->start(p,b,pgc);

    // WSF Gages
    if(p->P51>0)
        pwsf->height_gauge(p,b,pgc,b->eta);

    // discharge gauges: the face discharges of the continuity equation (the semi-implicit step fills FEx for them)
    if(pdischarge!=nullptr)
        pdischarge->start(p,pgc,[b](int ii, int jj){ return b->FEx(ii,jj); });

    if(p->P50>0)
        pwsf_theory->height_gauge(p,b,pgc,pflow);

    if((p->P52>0 && p->count%p->P54==0 && p->P55<0.0) || ((p->P52>0 && p->simtime>p->probeprinttime && p->P55>0.0) || (p->count==0 &&  p->P55>0.0)))
        pwsfline->start(p,b,pgc,pflow,b->eta);

    if((p->P56>0 && p->count%p->P54==0 && p->P55<0.0) || ((p->P56>0 && p->simtime>p->probeprinttime && p->P55>0.0) || (p->count==0 &&  p->P55>0.0)))
        pwsfline_y->start(p,b,pgc,pflow,b->eta);

    // DA Gages
    if(p->P63>0 && p->count%p->P54==0)
        pprobe->start(p,b,pgc);

    // Hs
    if(p->P110==1)
        phs->start(p,pgc,b->eta,b->Hs);

    // Print state out based on iteration
    if(p->P40>0 && p->P41>0 && p->count%p->P41==0 && p->P42<0.0 && (p->P46==0 || (p->count>=p->P46_is && p->count<p->P46_ie)))
    {
        pstate->write(p,b,pgc);
    }

    // Print state out based on time
    if(p->P40>0 && p->P42>0.0 && (p->simtime>p->stateprinttime || p->count==0) && (p->P47==0 || (p->simtime>=p->P47_ts && p->simtime<p->P47_te)))
    {
        pstate->write(p,b,pgc);

        p->stateprinttime+=p->P42;
    }

    if(p->P55>0.0 && (p->simtime>p->probeprinttime || p->count==0))
        p->probeprinttime+=p->P55;
}

void sflow_vtp_fsf::print_end(lexer *p, fdm2D* b, ghostcell* pgc, sflow_turbulence *pturb, sediment *psed)
{
    // the state at the end of the run, also when it ends between two outputs (N 45 before P 182)
    if(p->P10>0 && (p->P181>0 || p->P182>0.0) && last_print!=p->count)
        print2D(p,b,pgc,pturb,psed);
}

namespace
{
// The values of a slice at the nodes of the piece (the mean of the four cells around a node, as
// interpolation::sl_ipol4, in the order of TPSLICELOOP) as floats, appended to the piece in one block: the same bytes
// as the loop over the nodes with one call and one write per value, in a fraction of the time (the printer of the
// free surface was half of the time of an output on the main thread)
inline bool node_fast(lexer *p)
{
    return !gcsl_yskip(p);
}

void node4(lexer *p, vtp_piece_buffer &bin, std::vector<float> &w, slice &f)
{
    w.resize(size_t(p->knox+1)*size_t(p->knoy+1));
    size_t m=0;

    if(node_fast(p))
    {
        const double *V = f.V;
        const int nj = p->jmax;

        for(int a=-1; a<p->knox; ++a)
        {
            int q = (a - p->imin)*nj + (-1 - p->jmin);

            for(int c=-1; c<p->knoy; ++c, ++q)
            w[m++] = float(0.25*(V[q] + V[q+nj] + V[q+1] + V[q+nj+1]));
        }
    }
    else
    for(int a=-1; a<p->knox; ++a)
    for(int c=-1; c<p->knoy; ++c)
    w[m++] = float(0.25*(f(a,0) + f(a+1,0) + f(a,0) + f(a+1,0)));

    bin.write((const char*)w.data(), std::streamsize(w.size()*sizeof(float)));
}

void node4v(lexer *p, vtp_piece_buffer &bin, std::vector<float> &w, slice &f1, slice &f2, slice &f3)
{
    w.resize(3*size_t(p->knox+1)*size_t(p->knoy+1));
    size_t m=0;

    if(node_fast(p))
    {
        const double *V1 = f1.V, *V2 = f2.V, *V3 = f3.V;
        const int nj = p->jmax;

        for(int a=-1; a<p->knox; ++a)
        {
            int q = (a - p->imin)*nj + (-1 - p->jmin);

            for(int c=-1; c<p->knoy; ++c, ++q)
            {
            w[m++] = float(0.25*(V1[q] + V1[q+nj] + V1[q+1] + V1[q+nj+1]));
            w[m++] = float(0.25*(V2[q] + V2[q+nj] + V2[q+1] + V2[q+nj+1]));
            w[m++] = float(0.25*(V3[q] + V3[q+nj] + V3[q+1] + V3[q+nj+1]));
            }
        }
    }
    else
    for(int a=-1; a<p->knox; ++a)
    for(int c=-1; c<p->knoy; ++c)
    {
    w[m++] = float(0.25*(f1(a,0) + f1(a+1,0) + f1(a,0) + f1(a+1,0)));
    w[m++] = float(0.25*(f2(a,0) + f2(a+1,0) + f2(a,0) + f2(a+1,0)));
    w[m++] = float(0.25*(f3(a,0) + f3(a+1,0) + f3(a,0) + f3(a+1,0)));
    }

    bin.write((const char*)w.data(), std::streamsize(w.size()*sizeof(float)));
}

// the wet flags at the nodes: the part of the four cells that is wet
void node4wet(lexer *p, vtp_piece_buffer &bin, std::vector<float> &w)
{
    w.resize(size_t(p->knox+1)*size_t(p->knoy+1));
    size_t m=0;
    const int *wet = p->wet;
    const int nj = p->jmax;

    for(int a=-1; a<p->knox; ++a)
    {
        int q = (a - p->imin)*nj + (-1 - p->jmin);

        for(int c=-1; c<p->knoy; ++c, ++q)
        w[m++] = 0.25*float((wet[q] + wet[q+nj] + wet[q+1] + wet[q+nj+1]));
    }

    bin.write((const char*)w.data(), std::streamsize(w.size()*sizeof(float)));
}
}

void sflow_vtp_fsf::print2D(lexer *p, fdm2D* b, ghostcell* pgc, sflow_turbulence *pturb, sediment *psed)
{
    // multi-block grid: the fields beyond the ring of the native grid (reefamr_rim.h)
    reefamr_rim r(p,rim);

    if(r.on())
    {
    for(slice *f : {(slice*)&b->eta,(slice*)&b->bed,(slice*)&b->hp,(slice*)&b->U,(slice*)&b->V,(slice*)&b->ws,(slice*)&b->press,
                    (slice*)&b->eddyv,(slice*)&b->breaking_print,(slice*)&b->test,(slice*)&b->fs,(slice*)&b->Hs})
    r.plane(*f);

    r.plane(p->wet);
    }

    last_print = p->count;

    int num = 0;
    if(p->P15==1)
        num = p->printcount;
    else if(p->P15==2)
        num = p->count;
    
    const bool files = lagoon_output::vtu_files(p);  // P 18 1: the store instead (until it gives up)
    if(p->mpirank==0 && files)
    {
        output_folder("./REEF3D_SFLOW_VTP_FSF");  // the folder with the first file
        pvtp(p,b,pgc,pturb,psed,num);
    }

    if(p->origin_i==0 && p->origin_j==0)
    {
        i=0;
        j=0;
        p->wet[Im1Jm1] = p->wet[IJ];
    }

    if(p->origin_i==0 && p->gknoy==p->knoy+p->origin_j)
    {
        i=0;
        j=p->knoy-1;
        p->wet[Im1Jp1] = p->wet[IJ];
    }

    if(p->gknox==p->knox+p->origin_i && p->origin_j==0)
    {
        i=p->knox-1;
        j=0;
        p->wet[Ip1Jm1] = p->wet[IJ];
    }

    if(p->gknox==p->knox+p->origin_i && p->gknoy==p->knoy+p->origin_j)
    {
        i=p->knox-1;
        j=p->knoy-1;
        p->wet[Ip1Jp1] = p->wet[IJ];
    }

    // offsets
    n=0;
    offset[n]=0;
    ++n;

    // Points
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D*3+sizeof(int);
    ++n;

    // velocity
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D*3+sizeof(int);
    ++n;

    // pressure
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
    ++n;

    // eddyv
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
    ++n;

    // k and eps
    pturb->offset_ParaView_2D(p,offset,n);

    // eta
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
    ++n;

    // waterlevel
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
    ++n;

    // wetdry
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
    ++n;

    // breaking
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
    ++n;

    // test
    if(p->P23==1)
    {
        offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
        ++n;
    }

    // fb
    if(p->P28==1)
    {
        offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
        ++n;
    }

    // Hs
    if(p->P110==1)
    {
        offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
        ++n;
    }

    // atmospheric forcing (W 200)
    if(b->met!=nullptr)
        b->met->offset_vtp(p,offset,n);

    // REEF3D::HYDRO
    if(b->hydro!=nullptr)
        b->hydro->offset_vtp(p,offset,n);

    // slide layer (W 150)
    if(b->slide!=nullptr)
        b->slide->offset_vtp(p,offset,n);

    // substances (A 245)
    if(b->trans!=nullptr)
        b->trans->offset_vtp(p,offset,n);

    // Cells
    offset[n]=offset[n-1] + sizeof(int)*p->polygon_sum*3+sizeof(int);
    ++n;
    offset[n]=offset[n-1] + sizeof(int)*p->polygon_sum+sizeof(int);
    ++n;

    // Open File
    sprintf(name,"./REEF3D_SFLOW_VTP_FSF/REEF3D-SFLOW-FSF-%08i-%06i.vtp",num,p->mpirank+1);
    // the piece in memory: lagoon_surface::piece writes the file where it is wanted (vtp_piece_buffer.h)
    std::ostringstream result(std::ios::out | std::ios::binary);
    vtp_piece_buffer bin;
    std::vector<float> nodebuf;

    vtp3D::beginning(p,result,p->pointnum2D,0,0,0,p->polygon_sum);

    n=0;
    result<<"<Points>\n";
    result<<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"</Points>\n";

    result<<"<PointData>\n";
    result<<"<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"<DataArray type=\"Float32\" Name=\"pressure\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"<DataArray type=\"Float32\" Name=\"eddyv\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    pturb->name_vtp(p,b,pgc,result,offset,n);
    result<<"<DataArray type=\"Float32\" Name=\"eta\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"<DataArray type=\"Float32\" Name=\"waterlevel\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"<DataArray type=\"Float32\" Name=\"wetdry\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"<DataArray type=\"Float32\" Name=\"breaking\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    if(p->P23==1)
    {
        result<<"<DataArray type=\"Float32\" Name=\"test\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;
    }
    if(p->P28==1)
    {
        result<<"<DataArray type=\"Float32\" Name=\"fb\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;
    }
    if(p->P110==1)
    {
        result<<"<DataArray type=\"Float32\" Name=\"Hs\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
        ++n;
    }
    if(b->met!=nullptr)
        b->met->name_vtp(result,offset,n);
    if(b->hydro!=nullptr)
        b->hydro->name_vtp(result,offset,n);
    if(b->slide!=nullptr)
        b->slide->name_vtp(result,offset,n);
    if(b->trans!=nullptr)
        b->trans->name_vtp(result,offset,n);
    result<<"</PointData>\n";

    vtp3D::polys(result,offset,n);

    vtp3D::ending(result);

    //----------------------------------------------------------------------------

    //  XYZ
    // the piece is made in one buffer: the header, then the binary part (so far a second copy of the binary part
    // was put together at the end, a third of the time of the printer)
    {
    const std::string head = result.str();
    bin.s.reserve(head.size() + size_t(p->pointnum2D)*96 + size_t(p->polygon_sum)*16 + 4096);
    bin.s += head;
    }

    iin=sizeof(float)*p->pointnum2D*3;
    bin.write((char*)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn=(p->geo_curv==1) ? p->XN2D[p->nij(i+1,j+1)] : p->XN[IP1];
        bin.write((char*)&ffn, sizeof(float));

        ffn=(p->geo_curv==1) ? p->YN2D[p->nij(i+1,j+1)] : p->YN[JP1];
        bin.write((char*)&ffn, sizeof(float));

        if(p->P73==0)
        {
            ffn=p->sl_ipol4eta(p->wet,b->eta,b->bed) + p->wd;
            if(p->wet[IJ]==1 && p->wet[Ip1J]==1 && p->wet[IJp1]==1 && p->wet[Ip1Jp1]==1)
                ffn = MAX(ffn,b->bednode(i,j)+p->A244);
        }
        else if(p->P73==1)
            ffn=0.5*(b->hx(i,j)+b->hx(i,j+1)) + p->sl_ipol4(b->bed);
        else if(p->P73==2)
            ffn=0.5*(b->hy(i,j)+b->hy(i+1,j)) + p->sl_ipol4(b->bed);
        else if(p->P73==3)
            ffn=p->sl_ipol4(b->eta) + p->wd;
        else
            ffn=0;

        bin.write((char*)&ffn, sizeof(float));
    }

    //  Velocities
    iin=sizeof(float)*p->pointnum2D*3;
    bin.write((char*)&iin, sizeof(int));
    node4v(p,bin,nodebuf,b->U,b->V,b->ws);

    //  Pressure
    iin=sizeof(float)*p->pointnum2D;
    bin.write((char*)&iin, sizeof(int));
    node4(p,bin,nodebuf,b->press);

    //  eddyv
    iin=sizeof(float)*p->pointnum2D;
    bin.write((char*)&iin, sizeof(int));
    node4(p,bin,nodebuf,b->eddyv);

    //  turbulence
    {std::ostringstream part(std::ios::out | std::ios::binary); pturb->print_2D(p,b,pgc,part); bin.s += part.str();}

    //  Eta
    iin=sizeof(float)*p->pointnum2D;
    bin.write((char*)&iin, sizeof(int));
    TPSLICELOOP
    {
        ffn=float(p->sl_ipol4eta_wd(p->wet,b->eta,b->bed));
        bin.write((char*)&ffn, sizeof(float));
    }

    //  Waterlevel
    iin=sizeof(float)*p->pointnum2D;
    bin.write((char*)&iin, sizeof(int));
    node4(p,bin,nodebuf,b->hp);

    //  wetdry
    iin=sizeof(float)*p->pointnum2D;
    bin.write((char*)&iin, sizeof(int));
    node4wet(p,bin,nodebuf);

    //  Breaking
    iin=sizeof(float)*p->pointnum2D;
    bin.write((char*)&iin, sizeof(int));
    node4(p,bin,nodebuf,b->breaking_print);

    //  test
    if(p->P23==1)
    {
        iin=sizeof(float)*p->pointnum2D;
        bin.write((char*)&iin, sizeof(int));
        node4(p,bin,nodebuf,b->test);
    }

    //  fb
    if(p->P28==1)
    {
        iin=sizeof(float)*p->pointnum2D;
        bin.write((char*)&iin, sizeof(int));
        node4(p,bin,nodebuf,b->fs);
    }

    //  Hs
    if(p->P110==1)
    {
        iin=sizeof(float)*p->pointnum2D;
        bin.write((char*)&iin, sizeof(int));
        node4(p,bin,nodebuf,b->Hs);
    }

    //  wind10, air_pressure, wind_stress (W 200)
    if(b->met!=nullptr)
        {std::ostringstream part(std::ios::out | std::ios::binary); b->met->print_vtp(p,part); bin.s += part.str();}
    if(b->hydro!=nullptr)
        {std::ostringstream part(std::ios::out | std::ios::binary); b->hydro->print_vtp(p,part); bin.s += part.str();}
    if(b->slide!=nullptr)
        {std::ostringstream part(std::ios::out | std::ios::binary); b->slide->print_vtp(p,part); bin.s += part.str();}
    if(b->trans!=nullptr)
        {std::ostringstream part(std::ios::out | std::ios::binary); b->trans->print_vtp(p,part); bin.s += part.str();}

    //  Connectivity and its offsets: the same for every output of a fixed grid, built once (they were 8 values per
    //  cell written one by one). Not kept with mesh refinement and multi-block grids, whose pieces change
    const bool conn_keep = (p->G1==0 && p->geo_mb==0);
    const long conn_id[6] = {long(p->polygon_sum),long(p->pointnum2D),long(p->knox),long(p->knoy),long(p->origin_i),long(p->origin_j)};
    bool conn_ok = conn_keep && !conn_cache.empty();

    for(int q=0; q<6 && conn_ok; ++q)
    conn_ok = (conn_key[q]==conn_id[q]);

    if(!conn_ok)
    {
    vtp_piece_buffer keep;
    keep.s.swap(bin.s);

    //  Connectivity
    iin=sizeof(int)*p->polygon_sum*3;
    bin.write((char*)&iin, sizeof(int));
    SLICEBASELOOP
    {
        // Triangle 1
        iin=int(b->nodeval(i-1,j-1))-1;
        bin.write((char*)&iin, sizeof(int));

        iin=int(b->nodeval(i,j-1))-1;
        bin.write((char*)&iin, sizeof(int));

        iin=int(b->nodeval(i,j))-1;
        bin.write((char*)&iin, sizeof(int));

        // Triangle 2
        iin=int(b->nodeval(i-1,j-1))-1;
        bin.write((char*)&iin, sizeof(int));

        iin=int(b->nodeval(i,j))-1;
        bin.write((char*)&iin, sizeof(int));

        iin=int(b->nodeval(i-1,j))-1;
        bin.write((char*)&iin, sizeof(int));
    }

    // Offset of Connectivity
    iin=sizeof(int)*p->polygon_sum;
    bin.write((char*)&iin, sizeof(int));
    for(n=0;n<p->polygon_sum;++n)
    {
        iin=(n+1)*3;
        bin.write((char*)&iin, sizeof(int));
    }


    conn_cache.swap(bin.s);
    bin.s.swap(keep.s);

        for(int q=0; q<6; ++q)
        conn_key[q] = conn_id[q];
    }

    bin.s += conn_cache;

    if(!conn_keep)
    conn_cache.clear();

    // the header, the binary part and the footer
    std::string piece;
    piece.swap(bin.s);
    {
    std::ostringstream foot;
    vtp3D::footer(foot);
    piece += foot.str();
    }

    // P 18: the piece in the LAGOON store (P 18 1: instead of the file, P 18 2: as well)
    lagoon_surface::piece(p,pgc,lagoon_free_surface,"SFLOW","free_surface","REEF3D_SFLOW_VTP_FSF",name,num,piece);

    // the store gave up at this output (its first, or a rank could not write): the piece is written,
    // and the parallel file now, after it
    if(p->mpirank==0 && !files && lagoon_output::vtu_files(p))
    {
        output_folder("./REEF3D_SFLOW_VTP_FSF");
        pvtp(p,b,pgc,pturb,psed,num);
    }

    ++p->printcount;

    // the maxima so far (P 112, P 115), with every print of the free surface
    if(pmax!=nullptr)
        pmax->write(p,b,pgc);
}

void sflow_vtp_fsf::amr_columns(const amr_column_lookup *amr)
{
    pwsf->amr = amr;
    pprobe->amr = amr;
    rim = amr->block_rim();
}

void sflow_vtp_fsf::flush_outputs()
{
    pwsf->flush_files();
    if(pdischarge!=nullptr)
    pdischarge->flush_files();
}

void sflow_vtp_fsf::finish(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(pmax!=nullptr)
        pmax->write(p,b,pgc);
}

void sflow_vtp_fsf::ckpt_fields(const std::function<void(const char*, char, double*)> &fd, const std::function<void(const char*, char, int*)> &fi)
{
    if(pmax!=nullptr)
        pmax->ckpt_fields(fd,fi);
}
