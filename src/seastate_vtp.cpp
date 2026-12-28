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

#include"seastate_vtp.h"
#include"fdm_seastate.h"
#include"lexer.h"
#include"ghostcell.h"
#include"runlog.h"
#include"lagoon_output.h"
#include"output_folder.h"
#include<sstream>

namespace
{
lagoon_surface *lagoon_seastate = nullptr;  // P 18
}

const char *seastate_vtp::scalar_name[seastate_vtp::nscalar] = {"Hs","Tm01","Tm-10","Tp","dir","spread","depth","wet"};

seastate_vtp::seastate_vtp(lexer *p, fdm_seastate *e, ghostcell *pgc, bool coupled) : own(coupled), ownprint(0)
{
    if(!own)
    {
    if(p->I40==0)
    p->printtime=0.0;

    p->printcount=0;
    }

}

void seastate_vtp::start(lexer *p, fdm_seastate *e, ghostcell *pgc)
{
    // print out based on iteration
    if((p->P181>0 && p->count%p->P181==0 && p->P182<0.0 && p->P10>0) || (p->count==0 && p->P182<0.0))
    print2D(p,e,pgc);

    // print out based on time
    if((p->simtime>p->printtime && p->P182>0.0 && p->P10>0) || (p->count==0 && p->P182>0.0))
    {
    print2D(p,e,pgc);

    p->printtime+=p->P182;
    }
}

float seastate_vtp::node_wet(lexer *p, fdm_seastate *e, slice &f)
{
    // node (i,j) is the corner of the cells (i,j), (i+1,j), (i,j+1), (i+1,j+1)
    double sum=0.0;
    int count=0;

    for(int qi=0; qi<2; ++qi)
    for(int qj=0; qj<2; ++qj)
    if(e->wet(i+qi,j+qj)==1)
    {
    sum += f(i+qi,j+qj);
    ++count;
    }

    return count>0 ? float(sum/double(count)) : 0.0f;
}

// the appended data go into one buffer, written to the file at once (a write of every value took about 50 ms per
// print of 90 000 cells)
static inline void vtp_put(std::string &buf, const void *x, size_t n)
{
    buf.append((const char*)x,n);
}

void seastate_vtp::write_scalar(lexer *p, fdm_seastate *e, slice &f, std::string &buf)
{
    iin=sizeof(float)*p->pointnum2D;
    vtp_put(buf,&iin,sizeof(int));

    TPSLICELOOP
    {
    ffn=node_wet(p,e,f);
    vtp_put(buf,&ffn,sizeof(float));
    }
}

void seastate_vtp::print2D(lexer *p, fdm_seastate *e, ghostcell *pgc)
{
    int num = 0;
    if(own)
    num = ownprint;
    else if(p->P15==1)
    num = p->printcount;
    else if(p->P15==2)
    num = p->count;

    // fill the ghost cells for the nodal values
    pgc->gcsl_start4(p,e->Hs,50);
    pgc->gcsl_start4(p,e->Tm01,50);
    pgc->gcsl_start4(p,e->Tm10,50);
    pgc->gcsl_start4(p,e->Tp,50);
    pgc->gcsl_start4(p,e->dir,50);
    pgc->gcsl_start4(p,e->spread,50);

    for(size_t q=0; q<xfield.size(); ++q)
    pgc->gcsl_start4(p,*xfield[q],50);

    const bool files = lagoon_output::vtu_files(p);  // P 18 1: the store instead (until it gives up)
    if(p->mpirank==0 && files)
    {
    output_folder("./REEF3D_SEASTATE_VTP");  // the folder with the first file
    pvtp(p,num);
    }

    // offsets
    n=0;
    offset[n]=0;
    ++n;

    // points
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D*3+sizeof(int);
    ++n;

    // scalars
    for(int q=0; q<nscalar+int(xfield.size()); ++q)
    {
    offset[n]=offset[n-1]+sizeof(float)*p->pointnum2D+sizeof(int);
    ++n;
    }

    // cells
    offset[n]=offset[n-1] + sizeof(int)*p->polygon_sum*3+sizeof(int);
    ++n;
    offset[n]=offset[n-1] + sizeof(int)*p->polygon_sum+sizeof(int);
    ++n;

    sprintf(name,"./REEF3D_SEASTATE_VTP/REEF3D-SEASTATE-%08i-%06i.vtp",num,p->mpirank+1);
    // the piece in memory: lagoon_surface::piece writes the file where it is wanted
    std::ostringstream result(std::ios::out | std::ios::binary);

    vtp3D::beginning(p,result,p->pointnum2D,0,0,0,p->polygon_sum);

    n=0;
    vtp3D::points(result,offset,n);

    result<<"<PointData>\n";
    for(int q=0; q<nscalar; ++q)
    {
    result<<"<DataArray type=\"Float32\" Name=\""<<scalar_name[q]<<"\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    }
    for(size_t q=0; q<xfield.size(); ++q)
    {
    result<<"<DataArray type=\"Float32\" Name=\""<<xname[q]<<"\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    }
    result<<"</PointData>\n";

    vtp3D::polys(result,offset,n);

    vtp3D::ending(result);

    //----------------------------------------------------------------------------

    std::string buf = result.str();     // the header, then the binary part
    const size_t nsc = size_t(nscalar) + xfield.size();
    buf.reserve(buf.size() + 256 + 4*size_t(p->pointnum2D)*(3 + nsc) + 16*size_t(p->polygon_sum) + 4*(4 + nsc));

    // XYZ: still water level
    iin=sizeof(float)*p->pointnum2D*3;
    vtp_put(buf,&iin,sizeof(int));
    TPSLICELOOP
    {
    ffn=p->XN[IP1];
    vtp_put(buf,&ffn,sizeof(float));

    ffn=p->YN[JP1];
    vtp_put(buf,&ffn,sizeof(float));

    ffn=p->wd;
    vtp_put(buf,&ffn,sizeof(float));
    }

    write_scalar(p,e,e->Hs,buf);
    write_scalar(p,e,e->Tm01,buf);
    write_scalar(p,e,e->Tm10,buf);
    write_scalar(p,e,e->Tp,buf);
    write_scalar(p,e,e->dir,buf);
    write_scalar(p,e,e->spread,buf);

    // depth: all fluid cells (sl_ipol4)
    iin=sizeof(float)*p->pointnum2D;
    vtp_put(buf,&iin,sizeof(int));
    TPSLICELOOP
    {
    ffn=float(p->sl_ipol4(e->depth));
    vtp_put(buf,&ffn,sizeof(float));
    }

    // wet: fraction of active neighbour cells
    iin=sizeof(float)*p->pointnum2D;
    vtp_put(buf,&iin,sizeof(int));
    TPSLICELOOP
    {
    ffn=0.25f*float(e->wet(i,j)+e->wet(i+1,j)+e->wet(i,j+1)+e->wet(i+1,j+1));
    vtp_put(buf,&ffn,sizeof(float));
    }

    for(size_t q=0; q<xfield.size(); ++q)
    write_scalar(p,e,*xfield[q],buf);

    // connectivity
    iin=sizeof(int)*p->polygon_sum*3;
    vtp_put(buf,&iin,sizeof(int));
    SLICEBASELOOP
    {
    // triangle 1
    iin=int(e->nodeval(i-1,j-1))-1;
    vtp_put(buf,&iin,sizeof(int));

    iin=int(e->nodeval(i,j-1))-1;
    vtp_put(buf,&iin,sizeof(int));

    iin=int(e->nodeval(i,j))-1;
    vtp_put(buf,&iin,sizeof(int));

    // triangle 2
    iin=int(e->nodeval(i-1,j-1))-1;
    vtp_put(buf,&iin,sizeof(int));

    iin=int(e->nodeval(i,j))-1;
    vtp_put(buf,&iin,sizeof(int));

    iin=int(e->nodeval(i-1,j))-1;
    vtp_put(buf,&iin,sizeof(int));
    }

    // offset of connectivity
    iin=sizeof(int)*p->polygon_sum;
    vtp_put(buf,&iin,sizeof(int));
    for(n=0;n<p->polygon_sum;++n)
    {
    iin=(n+1)*3;
    vtp_put(buf,&iin,sizeof(int));
    }

    {
    std::ostringstream foot;
    vtp3D::footer(foot);
    buf += foot.str();
    }

    // P 18: the piece in the LAGOON store ./REEF3D_SEASTATE.lagoon (P 18 1: instead of the file, P 18 2: as well)
    lagoon_surface::piece(p,pgc,lagoon_seastate,"SEASTATE","seastate","REEF3D_SEASTATE_VTP",name,num,buf);

    // the store gave up at this output: the piece is written, and the parallel file now, after it
    if(p->mpirank==0 && !files && lagoon_output::vtu_files(p))
    {
    output_folder("./REEF3D_SEASTATE_VTP");
    pvtp(p,num);
    }

    if(own)
    ++ownprint;
    else
    ++p->printcount;
}

void seastate_vtp::pvtp(lexer *p, int num)
{
    sprintf(name,"./REEF3D_SEASTATE_VTP/REEF3D-SEASTATE-%08i.pvtp",num);

    ofstream result;
    result.open(name);

    vtp3D::beginningParallel(p,result);

    vtp3D::pointsParallel(result);

    result<<"<PPointData>\n";
    for(int q=0; q<nscalar; ++q)
    result<<"<PDataArray type=\"Float32\" Name=\""<<scalar_name[q]<<"\"/>\n";
    for(size_t q=0; q<xname.size(); ++q)
    result<<"<PDataArray type=\"Float32\" Name=\""<<xname[q]<<"\"/>\n";
    result<<"</PPointData>\n";

    char pname[200];
    for(n=0; n<p->M10; ++n)
    {
    sprintf(pname,"REEF3D-SEASTATE-%08i-%06i.vtp",num,n+1);
    result<<"<Piece Source=\""<<pname<<"\"/>\n";
    }

    vtp3D::endingParallel(result);

    result.close();

    if(p->plog)
    p->plog->written(p,num,"seastate","wave_parameters",name,p->M10);
}
