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

#include"fsf_vtp.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"lagoon_store.h"
#include"output_folder.h"
#include"runlog.h"
#include<algorithm>
#include<array>
#include<cstring>
#include<unordered_map>

namespace
{
// a corner of the surface: x y z, u v w
using corner = std::array<float,6>;

struct place_hash
{
    size_t operator()(const std::array<uint32_t,3> &c) const
    {
        uint64_t h = 1469598103934665603ULL;
        for(uint32_t v : c)
        {
            h ^= v;
            h *= 1099511628211ULL;
            h ^= h>>29;
        }
        return size_t(h);
    }
};

// corners at the same place (bitwise) become one, triangles left without an area by that go
void weld(std::vector<corner> &points, std::vector<int32_t> &triangles)
{
    std::unordered_map<std::array<uint32_t,3>,int32_t,place_hash> known;
    known.reserve(points.size());
    std::vector<int32_t> number(points.size());
    std::vector<corner> kept;

    for(size_t q=0; q<points.size(); ++q)
    {
        std::array<uint32_t,3> place;
        for(int c=0; c<3; ++c)
        {
            const float v = points[q][c] + 0.0f;  // -0 as 0
            std::memcpy(&place[c],&v,sizeof(float));
        }
        const auto found = known.emplace(place,int32_t(kept.size()));
        if(found.second)
        kept.push_back(points[q]);
        number[q] = found.first->second;
    }

    size_t m = 0;
    for(size_t q=0; q+2<triangles.size(); q+=3)
    {
        const int32_t a = number[triangles[q]], b = number[triangles[q+1]], c = number[triangles[q+2]];
        if(a==b || b==c || c==a)
        continue;
        triangles[m++] = a;
        triangles[m++] = b;
        triangles[m++] = c;
    }
    triangles.resize(m);
    points.swap(kept);
}
}

// P 18: the surface of an output in the run's LAGOON store (./REEF3D_CFD.lagoon, set cfd_fsf): the triangles of all
// ranks, gathered on rank 0, which writes them. The .vtp files have every polygon with corners of its own and as the
// tetrahedra give them; here the triangles share their corners, also across the ranks, and all face the water (the
// rising phi), so the surface can be shaded. True on every rank when the output is in the store.
bool fsf_vtp::store(lexer *p, fdm *a, ghostcell *pgc, int num)
{
    if(p->P18<=0)
    return false;

    std::vector<corner> points(ccptcount);
    for(int m=0; m<ccptcount; ++m)
    for(int c=0; c<3; ++c)
    points[m][c] = float(ccpt[m][c]);

    std::vector<int32_t> triangles;
    triangles.reserve(size_t(facount)*6);
    for(int f=0; f<facount; ++f)
    {
        if(numpt[f]<3)
        continue;

        // from the air to the water in the tetrahedron the polygon is from
        const int *t = tri[factet[f]];
        double wet[3] = {0.0,0.0,0.0}, dry[3] = {0.0,0.0,0.0};
        int nwet=0, ndry=0;
        for(int q1=0; q1<4; ++q1)
        {
            const bool in = ls[t[q1]]>=zero;
            (in ? nwet : ndry)++;
            for(int c=0; c<3; ++c)
            (in ? wet : dry)[c] += pt[t[q1]][c];
        }
        double to[3];
        for(int c=0; c<3; ++c)
        to[c] = wet[c]/double(MAX(nwet,1)) - dry[c]/double(MAX(ndry,1));

        // the polygon as in the .vtp files: three corners, or four in the order 0 1 3 2
        const int round[2][3] = {{0,1,numpt[f]==4 ? 3 : 2},{0,3,2}};
        for(int half=0; half<numpt[f]-2; ++half)
        {
            const int k[3] = {facet[f][round[half][0]], facet[f][round[half][1]], facet[f][round[half][2]]};
            double e1[3], e2[3];
            for(int c=0; c<3; ++c)
            {
                e1[c] = ccpt[k[1]][c]-ccpt[k[0]][c];
                e2[c] = ccpt[k[2]][c]-ccpt[k[0]][c];
            }
            const double side = (e1[1]*e2[2]-e1[2]*e2[1])*to[0] + (e1[2]*e2[0]-e1[0]*e2[2])*to[1] + (e1[0]*e2[1]-e1[1]*e2[0])*to[2];
            triangles.push_back(k[0]);
            triangles.push_back(side>=0.0 ? k[1] : k[2]);
            triangles.push_back(side>=0.0 ? k[2] : k[1]);
        }
    }
    weld(points,triangles);

    for(corner &c : points)
    {
        c[3] = float(p->ccipol1_print(a->u,c[0],c[1],c[2]));
        c[4] = float(p->ccipol2_print(a->v,c[0],c[1],c[2]));
        c[5] = float(p->ccipol3_print(a->w,c[0],c[1],c[2]));
    }

    // the pieces of all ranks
    const int mine[2] = {int(points.size()), int(triangles.size())};
    std::vector<int> each(2*size_t(p->mpi_size)), npoint(p->mpi_size), ncorner(p->mpi_size), dpoint(p->mpi_size), dcorner(p->mpi_size);
    MPI_Gather(mine,2,MPI_INT,each.data(),2,MPI_INT,0,pgc->mpi_comm);
    size_t np=0, nc=0;
    if(p->mpirank==0)
    for(int r=0; r<p->mpi_size; ++r)
    {
        npoint[r] = each[2*r];
        ncorner[r] = each[2*r+1];
        dpoint[r] = int(np);
        dcorner[r] = int(nc);
        np += size_t(npoint[r]);
        nc += size_t(ncorner[r]);
    }

    std::vector<corner> all(np+1);
    std::vector<int32_t> connectivity(nc+1);
    MPI_Datatype row;
    MPI_Type_contiguous(6,MPI_FLOAT,&row);
    MPI_Type_commit(&row);
    MPI_Gatherv(points.data(),mine[0],row,all.data(),npoint.data(),dpoint.data(),row,0,pgc->mpi_comm);
    MPI_Gatherv(triangles.data(),mine[1],MPI_INT32_T,connectivity.data(),ncorner.data(),dcorner.data(),MPI_INT32_T,0,pgc->mpi_comm);
    MPI_Type_free(&row);

    int stored = 0;
    if(p->mpirank==0)
    {
        all.resize(np);
        connectivity.resize(nc);
        for(int r=1; r<p->mpi_size; ++r)
        for(int q1=0; q1<ncorner[r]; ++q1)
        connectivity[size_t(dcorner[r])+q1] += dpoint[r];
        if(p->mpi_size>1)
        weld(all,connectivity);

        if(!writer)
        {
            std::string run;
            if(p->plog)
            run = "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p->plog->id()) + "}";
            writer = std::make_unique<lagoon_particles>("./REEF3D_CFD.lagoon","CFD","cfd_fsf","water_surface","REEF3D_CFD_FSF",run,
                                                        std::vector<lagoon_particles::field>{{"velocity",3,false}},1,"polys");
            writer->chunk_rows(0);
        }

        std::vector<float> xyz(3*all.size()), velocity(3*all.size());
        for(size_t m=0; m<all.size(); ++m)
        for(int c=0; c<3; ++c)
        {
            xyz[3*m+c] = all[m][c];
            velocity[3*m+c] = all[m][3+c];
        }
        std::vector<int32_t> offsets(connectivity.size()/3);
        for(size_t m=0; m<offsets.size(); ++m)
        offsets[m] = int32_t(3*(m+1));
        stored = writer->output(p->simtime,num,all.size(),xyz.data(),{velocity.data()},connectivity,offsets) ? 1 : 0;
    }
    MPI_Bcast(&stored,1,MPI_INT,0,pgc->mpi_comm);
    return stored==1;
}

void fsf_vtp::print(lexer* p, fdm* a, int num)
{
    output_folder("./REEF3D_CFD_FSF");  // the folder with the first file

    if(p->mpirank==0)
        pvtp(p,num);

    //---------------------------------------------

    polygon_num=facount;

    polygon_sum=0;
    for(n=0;n<polygon_num;++n)
        polygon_sum+=numpt[n];

    vertice_num = ccptcount;

    //---------------------------------------------
    n=0;
    offset[n]=0;
    ++n;
    offset[n]=offset[n-1] + sizeof(float)*vertice_num*3 + sizeof(int);
    ++n;
    //Data
    offset[n]=offset[n-1] + sizeof(float)*vertice_num*3 + sizeof(int);
    ++n;
    offset[n]=offset[n-1] + sizeof(float)*vertice_num + sizeof(int);
    ++n;
    //End Data
    offset[n]=offset[n-1] + sizeof(int)*polygon_sum + sizeof(int);
    ++n;
    offset[n]=offset[n-1] + sizeof(int)*polygon_num+ sizeof(int);
    ++n;
    //---------------------------------------------

    ofstream result;
    sprintf(name,"./REEF3D_CFD_FSF/REEF3D-CFD-FSF-%08i-%06i.vtp",num,p->mpirank+1);
    result.open(name, ios::binary);

    vtp3D::beginning(p,result,vertice_num,0,0,0,polygon_num);

    n=0;
    vtp3D::points(result,offset,n);

    result<<"<PointData>\n";
    result<<"<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"<DataArray type=\"Float32\" Name=\"elevation\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    result<<"</PointData>\n";

    vtp3D::polys(result, offset, n);

    vtp3D::ending(result);

    //----------------------------------------------------------------------------

    float ffn;
    int iin;
    //  XYZ
    iin=sizeof(float)*vertice_num*3;
    result.write((char*)&iin, sizeof(int));
    for(n=0;n<vertice_num;++n)
    {
        ffn=ccpt[n][0];
        result.write((char*)&ffn, sizeof(float));

        ffn=ccpt[n][1];
        result.write((char*)&ffn, sizeof(float));

        ffn=ccpt[n][2];
        result.write((char*)&ffn, sizeof(float));
    }

    //  Velocity
    iin=sizeof(float)*vertice_num*3;
    result.write((char*)&iin, sizeof(int));
    for(n=0;n<vertice_num;++n)
    {
        ffn=float(p->ccipol1_print(a->u,ccpt[n][0],ccpt[n][1],ccpt[n][2]));
        result.write((char*)&ffn, sizeof(float));

        ffn=float(p->ccipol2_print(a->v,ccpt[n][0],ccpt[n][1],ccpt[n][2]));
        result.write((char*)&ffn, sizeof(float));

        ffn=float(p->ccipol3_print(a->w,ccpt[n][0],ccpt[n][1],ccpt[n][2]));
        result.write((char*)&ffn, sizeof(float));
    }

    //  Elevation
    iin=sizeof(float)*vertice_num;
    result.write((char*)&iin, sizeof(int));
    for(n=0;n<vertice_num;++n)
    {
        ffn=ccpt[n][2];
        result.write((char*)&ffn, sizeof(float));
    }

    //  Connectivity POLYGON
    iin=sizeof(int)*polygon_sum;
    result.write((char*)&iin, sizeof(int));
    for(n=0;n<polygon_num;++n)
    {
        if(numpt[n]==3)
        {
            iin=facet[n][0];
            result.write((char*)&iin, sizeof(int));

            iin=facet[n][1];
            result.write((char*)&iin, sizeof(int));

            iin=facet[n][2];
            result.write((char*)&iin, sizeof(int));
        }
        else if(numpt[n]==4)
        {
            iin=facet[n][0];
            result.write((char*)&iin, sizeof(int));

            iin=facet[n][1];
            result.write((char*)&iin, sizeof(int));

            iin=facet[n][3];
            result.write((char*)&iin, sizeof(int));

            iin=facet[n][2];
            result.write((char*)&iin, sizeof(int));
        }
    }

    //  Offset of Connectivity
    iin=sizeof(int)*polygon_num;
    result.write((char*)&iin, sizeof(int));
    iin=0;
    for(n=0;n<polygon_num;++n)
    {
        iin+= numpt[n];
        result.write((char*)&iin, sizeof(int));
    }

    result<<"\n</AppendedData>\n";
    result<<"</VTKFile>\n";

    result.close();
}
