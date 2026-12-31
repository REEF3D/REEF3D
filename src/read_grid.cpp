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

#include"lexer.h"
#include"reef3d_mpmd.h"
#include"gridfile_v2.h"
#include"geo_mesh.h"
#include<iostream>
#include<fstream>
#include<sys/stat.h>
#include<sys/types.h>
#include<mpi.h>
#include<iomanip>
#include"dmpart_api.h"

// DIVEMesh grid, format v2 (see gridfile_v2.h)
//
// per rank: DIVEMesh_Grid/grid-%06i.dat   cell flags, nodes, boundary and parallel surfaces,
//                                         column flags, geodat bed level, data
// all ranks: DIVEMesh_Grid/grid-geometry.dat  solid (S) and topo (T) entities as triangles
//
// The solid and topo fields, the bed levels and the ghost cell estimates are built by
// REEF3D from the triangles (lexer::grid_solids, geometry core), not read.
//
// M 40: the grid files of the ranks from the global grid file of DIVEMesh (M 50 1, 2:
// DIVEMesh_Grid/grid-global.dat): rank 0 decomposes the grid for the M 10 ranks of the run with the
// decomposition of DIVEMesh (dmpart, the keys of the DIVEMesh control file: M 20, ...) and sends every
// rank its file in memory, the same file DIVEMesh would write for that number of ranks.
// M 40 0: the files of the ranks if DIVEMesh wrote them, else the global file; M 40 1: the global file.

// A periodic side between two ranks (d 0: x, 1: y): older versions of DIVEMesh list its faces for the exchange of the 3D
// arrays, not for the slices. The water level, the depth and the flags of the columns beyond the side had the values of a wall.
static void periodic_slice(lexer *p, int d)
{
    const int n = d==0 ? p->knoy : p->knox;

    auto side = [&](int nb, int &num, int **&list, int &numco, int **&listco, int e)
    {
        if(nb<0)
        return;

        if(num==0)
        {
        num = n;
        p->Iarray(list,num,2);
        for(int q=0; q<n; ++q)
        {
            list[q][d]=e;
            list[q][1-d]=q;
        }
        }

        // the corners: no version of DIVEMesh lists those of a periodic side
        if(numco>0)
        return;

        numco = 2;
        p->Iarray(listco,numco,4);
        listco[0][1-d]=-1;
        listco[1][1-d]=n;
        listco[0][d]=listco[1][d]=e;
    };

    if(d==0)
    {
    side(p->nb1,p->gcslpara1_count,p->gcslpara1,p->gcslparaco1_count,p->gcslparaco1,0);
    side(p->nb4,p->gcslpara4_count,p->gcslpara4,p->gcslparaco4_count,p->gcslparaco4,p->knox-1);
    }

    if(d==1)
    {
    side(p->nb3,p->gcslpara3_count,p->gcslpara3,p->gcslparaco3_count,p->gcslparaco3,0);
    side(p->nb2,p->gcslpara2_count,p->gcslpara2,p->gcslparaco2_count,p->gcslparaco2,p->knoy-1);
    }
}

// A periodic side (DIVEMesh C 21, C 22) with one rank in that direction (d 0: x, FNPF; 1: y, FNPF, NHFLOW and SFLOW): the
// rank becomes its own neighbour. The halo exchange, the flags and the pressure or Laplace solver then treat the side as the
// partition boundary that it is with several ranks, for every field: the ghost cells come from the opposite end and no wall
// condition is set. Before, the side was a wall for these models (the periodic copy of the serial case covers the CFD fields only).
static void periodic_self(lexer *p, int d)
{
    int &per = d==0 ? p->periodic1 : p->periodic2;
    int &nbm = d==0 ? p->nb1 : p->nb3;
    int &nbp = d==0 ? p->nb4 : p->nb2;

    if(d==1 && p->j_dir!=1)
    return;

    if(per==2)
    periodic_slice(p,d);

    if(per!=1 || nbm>=0 || nbp>=0)
    return;

    const int nx=p->knox, ny=p->knoy, nz=p->knoz;
    const int nd = d==0 ? nx : ny, n = d==0 ? ny : nx;     // cells across and along the side
    const int csm = d==0 ? 1 : 3, csp = d==0 ? 4 : 2;

    nbm = nbp = p->mpirank;
    per = 2;

    // the wall faces of the side leave the boundary list
    int count=0;
    for(int m=0; m<p->gcb4_count; ++m)
    {
        const int cs=p->gcb4[m][3], e=p->gcb4[m][d];

        if((cs==csm && e==0) || (cs==csp && e==nd-1))
        continue;

        for(int q=0; q<5; ++q)
        p->gcb4[count][q]=p->gcb4[m][q];

        ++count;
    }
    p->gcb1_count=p->gcb2_count=p->gcb3_count=p->gcb4_count=p->gcb4a_count=p->gcb_fix=p->gcb_solid=p->gcb_topo=p->gcb_fb=p->gcwall_count=count;

    // the exchange lists of the 3D and the slice arrays: -x (1), +x (4) or -y (3), +y (2)
    int **&gm = d==0 ? p->gcpara1 : p->gcpara3,         **&gp = d==0 ? p->gcpara4 : p->gcpara2;
    int **&cm = d==0 ? p->gcparaco1 : p->gcparaco3,     **&cp = d==0 ? p->gcparaco4 : p->gcparaco2;
    int **&sm = d==0 ? p->gcslpara1 : p->gcslpara3,     **&sp = d==0 ? p->gcslpara4 : p->gcslpara2;
    int **&tm = d==0 ? p->gcslparaco1 : p->gcslparaco3, **&tp = d==0 ? p->gcslparaco4 : p->gcslparaco2;

    p->Iarray(gm,n*nz,16);
    p->Iarray(gp,n*nz,16);
    p->Iarray(sm,n,2);
    p->Iarray(sp,n,2);

    int m=0;
    for(int q=0; q<n; ++q)
    for(int kk=0; kk<nz; ++kk)
    {
        gm[m][d]=0;    gm[m][1-d]=q; gm[m][2]=kk; gm[m][3]=1;
        gp[m][d]=nd-1; gp[m][1-d]=q; gp[m][2]=kk; gp[m][3]=1;
        ++m;
    }
    (d==0 ? p->gcpara1_count : p->gcpara3_count) = m;
    (d==0 ? p->gcpara4_count : p->gcpara2_count) = m;

    for(int q=0; q<n; ++q)
    {
        sm[q][d]=0;    sm[q][1-d]=q;
        sp[q][d]=nd-1; sp[q][1-d]=q;
    }
    (d==0 ? p->gcslpara1_count : p->gcslpara3_count) = n;
    (d==0 ? p->gcslpara4_count : p->gcslpara2_count) = n;

    // the corners: the rows below the bed and above the top, the ghost columns at the two ends of the side (as DIVEMesh writes them)
    const int nco = 2*n + 2*nz;

    p->Iarray(cm,nco,3);
    p->Iarray(cp,nco,3);
    p->Iarray(tm,2,4);
    p->Iarray(tp,2,4);

    m=0;
    auto corner = [&](int q, int kk)
    {
        cm[m][d]=0;    cm[m][1-d]=q; cm[m][2]=kk;
        cp[m][d]=nd-1; cp[m][1-d]=q; cp[m][2]=kk;
        ++m;
    };

    for(int q=0; q<n; ++q)
    {
        corner(q,-1);
        corner(q,nz);
    }

    for(int kk=0; kk<nz; ++kk)
    {
        corner(-1,kk);
        corner(n,kk);
    }
    (d==0 ? p->gcparaco1_count : p->gcparaco3_count) = m;
    (d==0 ? p->gcparaco4_count : p->gcparaco2_count) = m;

    for(int q=0; q<2; ++q)
    {
        tm[q][1-d]=tp[q][1-d]=(q==0 ? -1 : n);
        tm[q][d]=0;
        tp[q][d]=nd-1;
    }
    (d==0 ? p->gcslparaco1_count : p->gcslparaco3_count) = 2;
    (d==0 ? p->gcslparaco4_count : p->gcslparaco2_count) = 2;

    p->gcpara_sum=p->gcpara1_count+p->gcpara2_count+p->gcpara3_count+p->gcpara4_count+p->gcpara5_count+p->gcpara6_count;
    p->gcparaco_sum=p->gcparaco1_count+p->gcparaco2_count+p->gcparaco3_count+p->gcparaco4_count+p->gcparaco5_count+p->gcparaco6_count;

    if(p->mpirank==0)
    cout<<(p->A10==2 ? "SFLOW" : (p->A10==3 ? "FNPF" : "NHFLOW"))<<": periodic in "<<(d==0 ? "x, one rank in x" : "y, one rank in y")<<endl;
}

void lexer::read_grid()
{
    int i,j,k,n,q;
    char name[100];
    
    gcwall_count=0;
    gcin_count=0;
    gcout_count=0;
    gcfsf_count=0;
    gcbed_count=0;
    
    gcpara1_count=gcpara2_count=gcpara3_count=gcpara4_count=gcpara5_count=gcpara6_count=0;
    gcparaco1_count=gcparaco2_count=gcparaco3_count=gcparaco4_count=gcparaco5_count=gcparaco6_count=0;
    
    surf_tot=0;
    
    const int padding = 6;
    snprintf(name,sizeof(name),"DIVEMesh_Grid/grid-%0*i.dat",padding,mpirank+1);
    
    gridv2::reader gf;
    
    // the grid of this rank: its file, or decomposed by REEF3D from the global file (M 40)
    struct stat st;
    
    // a run stopped to rebalance (G 46): restart from its checkpoint with the weighted partition
    if(!grid_inmem && stat("REEF3D_Checkpoint/rebalance",&st)==0)
    {
        I45 = 1;
        M40 = 1;
        M41 = 1;
        if(mpirank==0)
        cout<<"rebalance restart (REEF3D_Checkpoint/rebalance): I 45 1, M 40 1, M 41 1"<<endl;
    }

    const bool rankfile = (stat(name,&st)==0);
    const bool globfile = (stat("DIVEMesh_Grid/grid-global.dat",&st)==0);
    const bool decompose = !grid_inmem && (M40==1 || !rankfile) && globfile;
    
    if(!grid_inmem && M40==1 && !globfile)
    {
        if(mpirank==0)
        cout<<endl<<"!!! M 40 1 (or a rebalance restart, G 46) needs DIVEMesh_Grid/grid-global.dat: DIVEMesh M 50 1 or 2 !!!"<<endl<<endl;
        exit(1);
    }
    bool opened = false;
    
    if(decompose)
    {
        vector<char> mine;
        long long nb=0;
        int ok=1;
        
        if(mpirank==0)
        {
            const double t0 = MPI_Wtime();
            string msg;
            bool announced = false;
            
            cout<<"REEF3D decomposes DIVEMesh_Grid/grid-global.dat for "<<mpi_size<<" ranks (M 40 "<<M40<<")"<<endl;
            
            // the grid file of every rank sent as soon as it is built and then freed: rank 0 holds one at a time
            auto ready = [&]()
            {
                announced = true;
                MPI_Bcast(&ok,1,MPI_INT,0,reef3d_comm());
            };

            auto send = [&](int r, vector<char> &&b)
            {
                if(r==0)
                {
                    mine = std::move(b);
                    return;
                }

                nb = (long long)b.size();
                MPI_Send(&nb,1,MPI_LONG_LONG,r,4711,reef3d_comm());
                for(long long off=0; off<nb; off+=1<<30)
                MPI_Send(b.data()+off,int(min(nb-off,(long long)1<<30)),MPI_CHAR,r,4712,reef3d_comm());
                vector<char>().swap(b);
            };

            if(M10!=mpi_size || !dmpart::build_stream("DIVEMesh_Grid/grid-global.dat",mpi_size,send,ready,msg,M41))
            {
                if(M10!=mpi_size)
                msg = "M 10 "+to_string(M10)+" is not the number of ranks "+to_string(mpi_size);
                cout<<endl<<"!!! decomposition of the global grid file: "<<msg<<" !!!"<<endl<<endl;
                ok=0;
            }
            
            if(!announced)
            MPI_Bcast(&ok,1,MPI_INT,0,reef3d_comm());
            
            if(ok)
            {
                const streamsize pr = cout.precision();
                cout<<"decomposition "<<setprecision(3)<<MPI_Wtime()-t0<<" s"<<endl;
                cout.precision(pr);
            }
        }
        else
        {
            MPI_Bcast(&ok,1,MPI_INT,0,reef3d_comm());
            
            if(ok)
            {
                MPI_Recv(&nb,1,MPI_LONG_LONG,0,4711,reef3d_comm(),MPI_STATUS_IGNORE);
                mine.resize(size_t(nb));
                for(long long off=0; off<nb; off+=1<<30)
                MPI_Recv(mine.data()+off,int(min(nb-off,(long long)1<<30)),MPI_CHAR,0,4712,reef3d_comm(),MPI_STATUS_IGNORE);
            }
        }
        
        if(!ok)
        {
            MPI_Barrier(reef3d_comm());
            exit(1);
        }
        
        opened = gf.open_buffer(std::move(mine),name,gridv2::magic_grid);
    }
    else if(grid_inmem)
    opened = gf.open_buffer(std::move(grid_mem),"grid in memory",gridv2::magic_grid);
    else
    opened = gf.open(name,gridv2::magic_grid);
    
    if(!opened)
    {
        cout<<endl;
        cout<<"!!! "<<gf.error<<" !!!"<<endl;
        cout<<"!!! the grid has to be generated with DIVEMesh, grid format v2; please check the manual!"<<endl<<endl<<endl<<endl;
        exit(1);
    }
    
    gridv2::section sc;
    
    // --------------------------------------------------------------------------------------------
    // HEAD
    if(!gf.find("HEAD",sc))
    gf.fail(this,"section HEAD missing");
    
    vector<int> iv;
    vector<double> dv;
    sc.get_list(iv,dv);
    gf.check(sc);
    
    if(!sc.good || iv.size()<62 || dv.size()<19)
    gf.fail(this,"section HEAD too short");
    
    q=0;
    const int DM_M10 = iv[q++];
    
    if(mpirank==0)
    if(DM_M10!=M10 || M10!=mpi_size || DM_M10!=mpi_size)
    {
        cout<<endl;
        cout<<"!!! Inconsistent M 10 parameter, needs to be the same in REEF3D and DIVEMesh !"<<endl;
        cout<<"mpi_size: "<<mpi_size<<" REEFD M10: "<<M10<<" DIVEMesh M10: "<<DM_M10<<endl;
        cout<<"!!! please check the manual!"<<endl<<endl<<endl<<endl;
        exit(1);
    }
    
    knox = iv[q++];
    knoy = iv[q++];
    knoz = iv[q++];
    
    gknox = iv[q++];
    gknoy = iv[q++];
    gknoz = iv[q++];
    
    origin_i = iv[q++];
    origin_j = iv[q++];
    origin_k = iv[q++];
    
    gcwall_count = iv[q++];
    
    gcpara1_count = iv[q++];
    gcpara2_count = iv[q++];
    gcpara3_count = iv[q++];
    gcpara4_count = iv[q++];
    gcpara5_count = iv[q++];
    gcpara6_count = iv[q++];
    
    gcparaco1_count = iv[q++];
    gcparaco2_count = iv[q++];
    gcparaco3_count = iv[q++];
    gcparaco4_count = iv[q++];
    gcparaco5_count = iv[q++];
    gcparaco6_count = iv[q++];
    
    gcslpara1_count = iv[q++];
    gcslpara2_count = iv[q++];
    gcslpara3_count = iv[q++];
    gcslpara4_count = iv[q++];
    
    gcslparaco1_count = iv[q++];
    gcslparaco2_count = iv[q++];
    gcslparaco3_count = iv[q++];
    gcslparaco4_count = iv[q++];
    
    nb1 = iv[q++];
    nb2 = iv[q++];
    nb3 = iv[q++];
    nb4 = iv[q++];
    nb5 = iv[q++];
    nb6 = iv[q++];
    
    mx = iv[q++];
    my = iv[q++];
    mz = iv[q++];
    
    bcside1 = iv[q++];
    bcside2 = iv[q++];
    bcside3 = iv[q++];
    bcside4 = iv[q++];
    bcside5 = iv[q++];
    bcside6 = iv[q++];
    
    periodic1 = iv[q++];
    periodic2 = iv[q++];
    periodic3 = iv[q++];
    
    periodicX1 = iv[q++];
    periodicX2 = iv[q++];
    periodicX3 = iv[q++];
    periodicX4 = iv[q++];
    periodicX5 = iv[q++];
    periodicX6 = iv[q++];
    
    i_dir = iv[q++];
    j_dir = iv[q++];
    k_dir = iv[q++];
    
    P150 = iv[q++];
    cms_flag = iv[q++];
    
    const int DM_marge = iv[q++];
    const int DM_rank = iv[q++];
    
    if(DM_marge!=marge)
    gf.fail(this,"node margin of the grid file differs from REEF3D");
    
    if(DM_rank!=mpirank+1)
    gf.fail(this,"grid file belongs to another rank");
    
    q=0;
    dx  = dv[q++];
    DXM = dv[q++];
    DYM = dv[q++];
    DZM = dv[q++];
    
    originx = dv[q++];
    originy = dv[q++];
    originz = dv[q++];
    endx = dv[q++];
    endy = dv[q++];
    endz = dv[q++];
    
    global_xmin = dv[q++];
    global_ymin = dv[q++];
    global_zmin = dv[q++];
    global_xmax = dv[q++];
    global_ymax = dv[q++];
    global_zmax = dv[q++];
    
    global_orig_x = dv[q++];
    global_orig_y = dv[q++];
    alpha_grid = dv[q++];
    
    // --------------------------------------------------------------------------------------------
    // geometry: all ranks
    gridgeo = new geo_mesh();
    if(!grid_inmem)
    gridgeo->read(this,"DIVEMesh_Grid/grid-geometry.dat");

    // G 54, B 522 on the j faces: the blocks turned so that their open faces are the -i and +i face; G 55: the
    // blocks 1.. of a multi-block grid cut into pieces for the ranks
    if(G50==1)
    {
    gridgeo->turn_blocks(this);
    gridgeo->split_blocks(this);
    }
    
    solidread = gridgeo->solidread;
    toporead = gridgeo->toporead;
    
    // estimated by lexer::grid_solids
    solid_gcb_est = topo_gcb_est = 0;
    solid_gcbextra_est = topo_gcbextra_est = tot_gcbextra_est = 0;
    
    gcb1_count=gcb2_count=gcb3_count=gcb4_count=gcb4a_count=gcb_fix=gcb_solid=gcb_topo=gcb_fb=gcwall_count;
    
    gcpara_sum=gcpara1_count+gcpara2_count+gcpara3_count+gcpara4_count+gcpara5_count+gcpara6_count;
    gcparaco_sum=gcparaco1_count+gcparaco2_count+gcparaco3_count+gcparaco4_count+gcparaco5_count+gcparaco6_count;
    
    // the vertical margin of the 3D arrays (grid.h): one ghost layer for the semi-implicit NHFLOW on one Cartesian grid
    // (A 10 5, A 534 1, no mesh refinement G 1, no curvilinear or multi-block grid G 50)
    kmargin = margin;
    if(A10==5 && A534==1 && G1==0 && G50==0)
    kmargin = 1;

    // the margin in y: one ghost row for the semi-implicit NHFLOW with one cell in y (the same grids), whose kernels and
    // ghost cells reach one row; their slices keep the y ghost rows of the initialisation (gcsl_yskip); not with the
    // REEF3D::SEASTATE coupling (A 750), whose wave model works on the full margin
    jmargin = margin;
    if(A10==5 && A534==1 && G1==0 && G50==0 && gknoy==1 && A750==0)
    jmargin = 1;

    grid::assign_margin();
    
    Iarray(flag4,imax*jmax*kmax);
    Darray(flag_solid,imax*jmax*kmax);
    Darray(flag_topo,imax*jmax*kmax);
    Darray(solidbed,imax*jmax);
    Darray(topobed,imax*jmax);
    Darray(geobed,imax*jmax);
    Darray(bed,imax*jmax);
    Iarray(wet,imax*jmax);
    Iarray(wet_n,imax*jmax);
    Iarray(deep,imax*jmax);
    Darray(depth,imax*jmax);
    Darray(WL,imax*jmax);
    Darray(data,imax*jmax);
    Iarray(flagslice1,imax*jmax);
    Iarray(flagslice2,imax*jmax);
    Iarray(flagslice4,imax*jmax);
    
    for(n=0;n<imax*jmax*kmax;++n)
    flag4[n]=-1;
    
    for(n=0;n<imax*jmax*kmax;++n)
    flag_solid[n]=0.0;
    
    for(n=0;n<imax*jmax;++n)
    {
    flagslice1[n]=-10;
    flagslice2[n]=-10;
    flagslice4[n]=-10;
    }
    
    if(gcb4_count>0)
    {
    Iarray(gcb1, gcb1_count,6);
    Iarray(gcb2, gcb2_count,6);
    Iarray(gcb3, gcb3_count,6);
    Iarray(gcb4, gcb4_count,6);
    Iarray(gcb4a, gcb4a_count,6);
    
    Darray(gcd1, gcb1_count);
    Darray(gcd2, gcb2_count);
    Darray(gcd3, gcb3_count);
    Darray(gcd4, gcb4_count);
    Darray(gcd4a, gcb4a_count);
    }
    
    Iarray(gcpara1, gcpara1_count,16);
    Iarray(gcpara2, gcpara2_count,16);
    Iarray(gcpara3, gcpara3_count,16);
    Iarray(gcpara4, gcpara4_count,16);
    Iarray(gcpara5, gcpara5_count,16);
    Iarray(gcpara6, gcpara6_count,16);
    
    Iarray(gcparaco1, gcparaco1_count,3);
    Iarray(gcparaco2, gcparaco2_count,3);
    Iarray(gcparaco3, gcparaco3_count,3);
    Iarray(gcparaco4, gcparaco4_count,3);
    Iarray(gcparaco5, gcparaco5_count,3);
    Iarray(gcparaco6, gcparaco6_count,3);
    
    gcbsl1_count=gcbsl2_count=gcbsl3_count=gcbsl4_count=gcbsl4a_count=1;
    
    Iarray(gcbsl1, gcbsl1_count,6);
    Iarray(gcbsl2, gcbsl2_count,6);
    Iarray(gcbsl3, gcbsl3_count,6);
    Iarray(gcbsl4, gcbsl4_count,6);
    Iarray(gcbsl4a, gcbsl4a_count,6);
    
    Iarray(gcslin, gcin_count,6);
    Iarray(gcslout, gcout_count,6);
    
    Iarray(gcslpara1, gcslpara1_count,2);
    Iarray(gcslpara2, gcslpara2_count,2);
    Iarray(gcslpara3, gcslpara3_count,2);
    Iarray(gcslpara4, gcslpara4_count,2);
    
    Iarray(gcslparaco1, gcslparaco1_count,4);
    Iarray(gcslparaco2, gcslparaco2_count,4);
    Iarray(gcslparaco3, gcslparaco3_count,4);
    Iarray(gcslparaco4, gcslparaco4_count,4);
    
    Darray(XN,knox+1+4*marge);
    Darray(YN,knoy+1+4*marge);
    Darray(ZN,knoz+1+4*marge);
    
    // --------------------------------------------------------------------------------------------
    // FLAG
    {
    vector<int> fl;
    
    if(!gf.find("FLAG",sc) || !sc.get_rle(fl,size_t(knox)*size_t(knoy)*size_t(knoz)))
    gf.fail(this,"section FLAG missing or inconsistent");
    
    size_t m=0;
    for(i=0; i<knox; ++i)
    for(j=0; j<knoy; ++j)
    for(k=0; k<knoz; ++k)
    flag4[(i-imin)*jmax*kmax + (j-jmin)*kmax + k-kmin] = fl[m++];
    }
    
    // --------------------------------------------------------------------------------------------
    // NODE
    if(!gf.find("NODE",sc))
    gf.fail(this,"section NODE missing");
    
    for(i=-marge;i<knox+1+marge;++i)
    XN[IP]=sc.get_double();
    
    for(j=-marge;j<knoy+1+marge;++j)
    YN[JP]=sc.get_double();
    
    for(k=-marge;k<knoz+1+marge;++k)
    ZN[KP]=sc.get_double();
    
    if(!sc.good || !sc.done())
    gf.fail(this,"section NODE inconsistent");
    
    // --------------------------------------------------------------------------------------------
    // SURF: boundary surfaces
    if(!gf.find("SURF",sc))
    gf.fail(this,"section SURF missing");
    
    gcin_count=0;
    gcout_count=0;
    
    {
    vector<int> tb;
    
    if(!sc.get_table(tb,gcb4_count,5))
    gf.fail(this,"section SURF inconsistent");
    
    for(n=0; n<gcb4_count; ++n)
    {
        for(q=0; q<5; ++q)
        gcb4[n][q] = tb[5*n+q];     // i j k side group
        
        if(gcb4[n][4]==1 || gcb4[n][4]==6)
        ++gcin_count;
        
        if(gcb4[n][4]==2 || gcb4[n][4]==7 || gcb4[n][4]==8)
        ++gcout_count;
    }
    }
    
    if(!sc.good || !sc.done())
    gf.fail(this,"section SURF inconsistent");
    
    Iarray(gcin, gcin_count,6);
    Iarray(gcout, gcout_count,6);
    
    // --------------------------------------------------------------------------------------------
    // PARA: parallel surfaces
    {
    int **gcpara[6] = {gcpara1,gcpara2,gcpara3,gcpara4,gcpara5,gcpara6};
    const int num[6] = {gcpara1_count,gcpara2_count,gcpara3_count,gcpara4_count,gcpara5_count,gcpara6_count};
    
    if(!gf.find("PARA",sc))
    gf.fail(this,"section PARA missing");
    
    vector<int> tb;
    
    for(int d=0; d<6; ++d)
    {
        if(!sc.get_table(tb,num[d],3))
        gf.fail(this,"section PARA inconsistent");
        
        for(n=0; n<num[d]; ++n)
        {
        gcpara[d][n][0]=tb[3*n];
        gcpara[d][n][1]=tb[3*n+1];
        gcpara[d][n][2]=tb[3*n+2];
        gcpara[d][n][3]=1;
        }
    }
    
    if(!sc.good || !sc.done())
    gf.fail(this,"section PARA inconsistent");
    }
    
    // PACO: parallel corners
    {
    int **gcparaco[6] = {gcparaco1,gcparaco2,gcparaco3,gcparaco4,gcparaco5,gcparaco6};
    const int num[6] = {gcparaco1_count,gcparaco2_count,gcparaco3_count,gcparaco4_count,gcparaco5_count,gcparaco6_count};
    
    if(!gf.find("PACO",sc))
    gf.fail(this,"section PACO missing");
    
    vector<int> tb;
    
    for(int d=0; d<6; ++d)
    {
        if(!sc.get_table(tb,num[d],3))
        gf.fail(this,"section PACO inconsistent");
        
        for(n=0; n<num[d]; ++n)
        {
        gcparaco[d][n][0]=tb[3*n];
        gcparaco[d][n][1]=tb[3*n+1];
        gcparaco[d][n][2]=tb[3*n+2];
        }
    }
    
    if(!sc.good || !sc.done())
    gf.fail(this,"section PACO inconsistent");
    }
    
    // --------------------------------------------------------------------------------------------
    // SLFL: column flags
    {
    vector<int> fl;
    
    if(!gf.find("SLFL",sc) || !sc.get_rle(fl,size_t(knox)*size_t(knoy)))
    gf.fail(this,"section SLFL missing or inconsistent");
    
    size_t m=0;
    for(i=0; i<knox; ++i)
    for(j=0; j<knoy; ++j)
    flagslice4[(i-imin)*jmax + (j-jmin)] = fl[m++];
    }
    
    // SLPA: parallel slice surfaces
    {
    int **gcslpara[4] = {gcslpara1,gcslpara2,gcslpara3,gcslpara4};
    const int num[4] = {gcslpara1_count,gcslpara2_count,gcslpara3_count,gcslpara4_count};
    
    if(!gf.find("SLPA",sc))
    gf.fail(this,"section SLPA missing");
    
    vector<int> tb;
    
    for(int d=0; d<4; ++d)
    {
        if(!sc.get_table(tb,num[d],2))
        gf.fail(this,"section SLPA inconsistent");
        
        for(n=0; n<num[d]; ++n)
        {
        gcslpara[d][n][0]=tb[2*n];
        gcslpara[d][n][1]=tb[2*n+1];
        }
    }
    
    if(!sc.good || !sc.done())
    gf.fail(this,"section SLPA inconsistent");
    }
    
    // SLPC: parallel slice corners
    {
    int **gcslparaco[4] = {gcslparaco1,gcslparaco2,gcslparaco3,gcslparaco4};
    const int num[4] = {gcslparaco1_count,gcslparaco2_count,gcslparaco3_count,gcslparaco4_count};
    
    if(!gf.find("SLPC",sc))
    gf.fail(this,"section SLPC missing");
    
    vector<int> tb;
    
    for(int d=0; d<4; ++d)
    {
        if(!sc.get_table(tb,num[d],2))
        gf.fail(this,"section SLPC inconsistent");
        
        for(n=0; n<num[d]; ++n)
        {
        gcslparaco[d][n][0]=tb[2*n];
        gcslparaco[d][n][1]=tb[2*n+1];
        }
    }
    
    if(!sc.good || !sc.done())
    gf.fail(this,"section SLPC inconsistent");
    }
    
    // FNPF, NHFLOW, SFLOW (one grid), a periodic side on one rank: the rank is its own neighbour
    if(A10==3)
    periodic_self(this,0);

    if(A10==3 || A10==5 || (A10==2 && G1==0))
    periodic_self(this,1);

    // --------------------------------------------------------------------------------------------
    // GEOB: geodat bed level
    for(n=0;n<imax*jmax;++n)
    geobed[n]=global_zmin;
    
    if(gridgeo->geodat>0)
    {
        if(!gf.find("GEOB",sc))
        gf.fail(this,"section GEOB missing");
        
        for(i=0; i<knox; ++i)
        for(j=0; j<knoy; ++j)
        geobed[(i-imin)*jmax + (j-jmin)]=sc.get_double();
        
        if(!sc.good || !sc.done())
        gf.fail(this,"section GEOB inconsistent");
    }
    
    // DATA
    if(P150>0)
    {
        if(!gf.find("DATA",sc))
        gf.fail(this,"section DATA missing");
        
        for(i=0; i<knox; ++i)
        for(j=0; j<knoy; ++j)
        data[(i-imin)*jmax + (j-jmin)]=sc.get_double();
        
        if(!sc.good || !sc.done())
        gf.fail(this,"section DATA inconsistent");
    }
}
